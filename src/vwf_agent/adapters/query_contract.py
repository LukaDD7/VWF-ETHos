"""Strict Variant-Anchored Literature Query Contract & Self-Correction Feedback.

Design rationale (aligned with Excel Step 04, Fable rules, and PDAC v3.0):
- NEVER allow free-text mechanism or subtype-only queries (e.g., "VWD 2B mechanism")
  on PubMed / Europe PMC, which flood results with irrelevant papers.
- Every literature query MUST carry at least one validated standard variant
  identifier (rsID, cDNA HGVS, protein HGVS, verified mature-protein legacy name,
  or explicit PMIDs from HGMD Publication).
- First-pass retrieval keeps all VWD subtypes open (no subtype pre-filter) so
  cross-subtype cases (e.g., Type 1 het vs Type 3 hom) are never missed.
- When an agent submits an invalid or free-text query, the validator rejects it
  BEFORE any network call and returns a structured `ToolValidationFeedback` with
  exact invalid fields, actionable correction instructions, and a suggested valid
  payload derived from the target `NormalizedAllele` (if provided).
"""

from __future__ import annotations

import re
from typing import Any, Literal

from pydantic import Field, ValidationError

from ..normalize import AA3_TO_AA1, parse_protein_change
from ..schemas import NormalizedAllele, Wire

# Strict standard identifier patterns
_RSID_RE = re.compile(r"^rs\d{4,12}$")
_HGVS_C_RE = re.compile(
    r"^c\.-?\d+(?:[+-]\d+)?(?:_-?\d+(?:[+-]\d+)?)?(?:[ACGT]>[ACGT]|del[ACGT0-9]*|dup[ACGT0-9]*|ins[ACGT]+|delins[ACGT]+)$"
)
_HGVS_P_3_RE = re.compile(
    r"^p\.(?:[A-Z][a-z]{2}\d+(?:[A-Z][a-z]{2}|Ter|\*|fs(?:Ter\d+|\*\d+|X\d+)?)|[A-Z][a-z]{2}\d+_[A-Z][a-z]{2}\d+(?:del|dup|ins\S*))$"
)
_PROT_SHORT_RE = re.compile(r"^(?:p\.)?[ACDEFGHIKLMNPQRSTVWY]\d+[ACDEFGHIKLMNPQRSTVWY\*X]$")
_PMID_RE = re.compile(r"^\d{7,9}$")

# Free-text / subtype-noise keywords explicitly forbidden as standalone search terms
_FORBIDDEN_FREE_TEXT_KEYS = {"query", "free_text", "keywords", "subtype", "mechanism", "disease_filter"}

AlleleMatchVerdict = Literal[
    "ALLELE_MATCHED",
    "CONFLICTING_ALLELE_DETECTED",
    "NEEDS_FULLTEXT_CHECK",
]


class VariantLiteratureQuery(Wire):
    """Strictly validated variant-anchored query for PubMed / Europe PMC / LitVar2."""

    gene_symbol: Literal["VWF"] = "VWF"
    rsid: str | None = None
    hgvs_c: str | None = None
    hgvs_p: str | None = None
    protein_short: str | None = None
    legacy_mature_protein: str | None = None
    legacy_offset_verified: bool = False
    pmids: list[str] = Field(default_factory=list)
    max_results: int = Field(default=25, ge=1, le=200)


class ToolValidationFeedback(Wire):
    """Actionable self-correction feedback returned to an Agent on invalid tool input."""

    ok: bool
    error_codes: list[str] = Field(default_factory=list)
    invalid_fields: dict[str, Any] = Field(default_factory=dict)
    correction_guidance: list[str] = Field(default_factory=list)
    suggested_valid_payload: dict[str, Any] | None = None
    validated_query: VariantLiteratureQuery | None = None


def build_query_from_allele(allele: NormalizedAllele, *, max_results: int = 25) -> dict[str, Any]:
    """Mechanically build a valid query dict from a NormalizedAllele (never invents facts)."""
    payload: dict[str, Any] = {"gene_symbol": "VWF", "max_results": max_results}
    if allele.rsid and _RSID_RE.match(allele.rsid):
        payload["rsid"] = allele.rsid
    if allele.canonical_hgvs_c and _HGVS_C_RE.match(allele.canonical_hgvs_c):
        payload["hgvs_c"] = allele.canonical_hgvs_c
    if allele.canonical_hgvs_p and _HGVS_P_3_RE.match(allele.canonical_hgvs_p):
        payload["hgvs_p"] = allele.canonical_hgvs_p
        parsed = parse_protein_change(allele.canonical_hgvs_p)
        if parsed:
            ref3, pos, alt3 = parsed
            r1 = AA3_TO_AA1.get(ref3.lower())
            a1 = AA3_TO_AA1.get(alt3.lower())
            if r1 and a1:
                payload["protein_short"] = f"{r1}{pos}{a1}"
    if allele.legacy_mature_protein and allele.legacy_offset_verified:
        payload["legacy_mature_protein"] = allele.legacy_mature_protein
        payload["legacy_offset_verified"] = True
    if allele.hgmd_publications:
        valid_pmids = [p for p in allele.hgmd_publications if _PMID_RE.match(p)]
        if valid_pmids:
            payload["pmids"] = valid_pmids
    return payload


def validate_literature_query(
    raw_params: dict[str, Any],
    *,
    allele: NormalizedAllele | None = None,
) -> ToolValidationFeedback:
    """Validate raw Agent tool parameters and emit structured revision feedback on error."""
    error_codes: list[str] = []
    invalid_fields: dict[str, Any] = {}
    guidance: list[str] = []

    suggested = build_query_from_allele(allele) if allele is not None else None

    # 1. Detect forbidden free-text / subtype / mechanism parameters before Pydantic
    for bad_key in sorted(_FORBIDDEN_FREE_TEXT_KEYS & set(raw_params.keys())):
        error_codes.append("FREE_TEXT_OR_SUBTYPE_QUERY_FORBIDDEN")
        invalid_fields[bad_key] = raw_params[bad_key]
        guidance.append(
            f"Remove parameter '{bad_key}'. PubMed/Europe PMC retrieval MUST be anchored on "
            "standard variant identifiers (rsid, hgvs_c, hgvs_p, protein_short, verified "
            "legacy_mature_protein, or explicit pmids) and must keep all VWD subtypes open on pass 1."
        )

    if error_codes:
        return ToolValidationFeedback(
            ok=False,
            error_codes=list(dict.fromkeys(error_codes)),
            invalid_fields=invalid_fields,
            correction_guidance=guidance,
            suggested_valid_payload=suggested,
        )

    # 2. Strict Wire schema check (catches any other undeclared fields or wrong types)
    try:
        q = VariantLiteratureQuery.model_validate(raw_params)
    except ValidationError as exc:
        for err in exc.errors():
            loc = ".".join(str(x) for x in err["loc"])
            invalid_fields[loc] = err.get("input")
            error_codes.append(f"SCHEMA_ERROR:{err['type']}")
            guidance.append(f"Fix field '{loc}': {err['msg']}.")
        return ToolValidationFeedback(
            ok=False,
            error_codes=list(dict.fromkeys(error_codes)),
            invalid_fields=invalid_fields,
            correction_guidance=guidance,
            suggested_valid_payload=suggested,
        )

    # 3. Validate exact identifier formats
    if q.rsid is not None and not _RSID_RE.match(q.rsid.strip()):
        error_codes.append("INVALID_RSID_FORMAT")
        invalid_fields["rsid"] = q.rsid
        guidance.append("`rsid` must match '^rs\\d{4,12}$' (e.g., 'rs61749370').")

    if q.hgvs_c is not None and not _HGVS_C_RE.match(q.hgvs_c.strip()):
        error_codes.append("INVALID_HGVS_C_FORMAT")
        invalid_fields["hgvs_c"] = q.hgvs_c
        guidance.append(
            "`hgvs_c` must be canonical cDNA HGVS without spaces (e.g., 'c.3797C>T', 'c.2435delC')."
        )

    if q.hgvs_p is not None and not _HGVS_P_3_RE.match(q.hgvs_p.strip()):
        error_codes.append("INVALID_HGVS_P_FORMAT")
        invalid_fields["hgvs_p"] = q.hgvs_p
        guidance.append(
            "`hgvs_p` must be 3-letter HGVS protein notation (e.g., 'p.Pro1266Leu', 'p.Pro812ArgfsTer31')."
        )

    if q.protein_short is not None and not _PROT_SHORT_RE.match(q.protein_short.strip()):
        error_codes.append("INVALID_PROTEIN_SHORT_FORMAT")
        invalid_fields["protein_short"] = q.protein_short
        guidance.append("`protein_short` must be 1-letter substitution format (e.g., 'P1266L').")

    if q.legacy_mature_protein is not None and not q.legacy_offset_verified:
        error_codes.append("UNVERIFIED_LEGACY_PROTEIN_FORBIDDEN")
        invalid_fields["legacy_mature_protein"] = q.legacy_mature_protein
        guidance.append(
            "`legacy_mature_protein` (e.g., 'Pro503Leu') can only be queried after +763 "
            "reference-AA verification (`legacy_offset_verified=True`)."
        )

    bad_pmids = [p for p in q.pmids if not _PMID_RE.match(p.strip())]
    if bad_pmids:
        error_codes.append("INVALID_PMID_FORMAT")
        invalid_fields["pmids"] = bad_pmids
        guidance.append("Every entry in `pmids` must be a 7-9 digit numeric PMID string (e.g., '30722078').")

    # 4. Require at least one standard variant identifier or explicit PMID
    has_anchor = any([
        q.rsid,
        q.hgvs_c,
        q.hgvs_p,
        q.protein_short,
        (q.legacy_mature_protein and q.legacy_offset_verified),
        bool(q.pmids),
    ])
    if not has_anchor:
        error_codes.append("MISSING_STANDARD_VARIANT_IDENTIFIER")
        guidance.append(
            "Provide at least one standard variant identifier: `rsid`, `hgvs_c`, `hgvs_p`, "
            "`protein_short`, verified `legacy_mature_protein`, or explicit `pmids`."
        )

    if error_codes:
        return ToolValidationFeedback(
            ok=False,
            error_codes=list(dict.fromkeys(error_codes)),
            invalid_fields=invalid_fields,
            correction_guidance=guidance,
            suggested_valid_payload=suggested,
        )

    return ToolValidationFeedback(ok=True, validated_query=q)


def _collect_variant_terms(query: VariantLiteratureQuery) -> list[str]:
    terms: list[str] = []
    if query.rsid:
        terms.append(query.rsid.strip())
    if query.hgvs_c:
        terms.append(query.hgvs_c.strip())
    if query.hgvs_p:
        terms.append(query.hgvs_p.strip())
        terms.append(query.hgvs_p.strip().removeprefix("p."))
    if query.protein_short:
        ps = query.protein_short.strip().removeprefix("p.")
        terms.append(ps)
    if query.legacy_mature_protein and query.legacy_offset_verified:
        terms.append(query.legacy_mature_protein.strip().removeprefix("p."))
    return list(dict.fromkeys(t for t in terms if t))


def build_pubmed_esearch_query(query: VariantLiteratureQuery) -> str:
    """Compile validated VariantLiteratureQuery into deterministic PubMed ESearch syntax."""
    terms = _collect_variant_terms(query)
    if not terms and query.pmids:
        return " OR ".join(f"{p}[uid]" for p in query.pmids)
    variant_clause = " OR ".join(f'"{t}"[All Fields]' for t in terms)
    gene_clause = '("VWF"[Title/Abstract] OR "von Willebrand"[Title/Abstract])'
    return f"{gene_clause} AND ({variant_clause})"


def build_epmc_query(query: VariantLiteratureQuery) -> str:
    """Compile validated VariantLiteratureQuery into deterministic Europe PMC REST syntax."""
    terms = _collect_variant_terms(query)
    if not terms and query.pmids:
        return " OR ".join(f"EXT_ID:{p}" for p in query.pmids)
    variant_clause = " OR ".join(f'"{t}"' for t in terms)
    gene_clause = '("VWF" OR "von Willebrand")'
    return f"{gene_clause} AND ({variant_clause})"


def classify_allele_hit(text: str, allele: NormalizedAllele) -> tuple[AlleleMatchVerdict, list[str]]:
    """Verify whether retrieved text mentions the exact target allele vs a conflicting allele.

    Prevents UC-09 cross-allele bleed (e.g., rs61749370 c.3797C>T / P1266L vs c.3797C>A / P1266Q).
    """
    if not text or not text.strip():
        return "NEEDS_FULLTEXT_CHECK", []

    lowered = text.lower()
    matched_tokens: list[str] = []

    target_tokens: list[str] = []
    if allele.canonical_hgvs_c:
        target_tokens.append(allele.canonical_hgvs_c)
        # Also allow spaced arrow form seen in PDFs like "c.3797C > T"
        target_tokens.append(allele.canonical_hgvs_c.replace(">", " > "))
    if allele.canonical_hgvs_p:
        target_tokens.append(allele.canonical_hgvs_p)
        target_tokens.append(allele.canonical_hgvs_p.removeprefix("p."))
        parsed = parse_protein_change(allele.canonical_hgvs_p)
        if parsed:
            ref3, pos, alt3 = parsed
            r1 = AA3_TO_AA1.get(ref3.lower())
            a1 = AA3_TO_AA1.get(alt3.lower())
            if r1 and a1:
                target_tokens.append(f"{r1}{pos}{a1}")
    if allele.legacy_mature_protein and allele.legacy_offset_verified:
        target_tokens.append(allele.legacy_mature_protein)
        target_tokens.append(allele.legacy_mature_protein.removeprefix("p."))

    for tok in dict.fromkeys(target_tokens):
        if tok.lower() in lowered:
            matched_tokens.append(tok)

    if matched_tokens:
        return "ALLELE_MATCHED", matched_tokens

    # Check if same nucleotide position or codon is mentioned with a DIFFERENT alt allele
    if allele.canonical_hgvs_c:
        m = re.match(r"^c\.(\d+)([ACGT])>([ACGT])$", allele.canonical_hgvs_c)
        if m:
            pos_str, ref_b, alt_b = m.groups()
            other_match = re.search(
                rf"c\.{pos_str}\s*{ref_b}\s*>\s*([ACGT])", text, re.IGNORECASE
            )
            if other_match and other_match.group(1).upper() != alt_b.upper():
                return "CONFLICTING_ALLELE_DETECTED", [other_match.group(0)]

    if allele.canonical_hgvs_p:
        parsed = parse_protein_change(allele.canonical_hgvs_p)
        if parsed:
            ref3, pos, alt3 = parsed
            other_p = re.search(rf"{ref3}{pos}([A-Z][a-z]{{2}})", text)
            if other_p and other_p.group(1).lower() != alt3.lower():
                return "CONFLICTING_ALLELE_DETECTED", [other_p.group(0)]

    return "NEEDS_FULLTEXT_CHECK", []
