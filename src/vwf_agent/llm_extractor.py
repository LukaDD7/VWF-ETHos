"""Isolated LLM extraction adapter + deterministic case/family deduplication.

Design principles (aligned with PDAC v3.0):
- Default execution is DRY_RUN / deterministic (0 external LLM calls).
- Live LLM execution requires explicit `execute=True` and a valid
  `GatewayRouteSpec` (OpenAI-compatible endpoint, API key from env var,
  never DashScope, never hardcoded secrets).
- Every LLM call emits a SHA-256 `TechnicalCallReceipt`.
- LLM NEVER computes ACMG/ClinGen rules or 2021 VWD guideline thresholds; it
  only proposes strictly typed candidate `EvidenceItem` / `CaseFamilyRecord`
  objects bound to verbatim quotes and locators.
"""

from __future__ import annotations

import json
import os
import re
import time
from typing import Any

from pydantic import ValidationError

from .env_loader import redact_secret_values
from .normalize import AA3_TO_AA1, generate_search_aliases
from .schemas import (
    CaseFamilyRecord,
    EvidenceItem,
    GatewayRouteSpec,
    NormalizedAllele,
    TechnicalCallReceipt,
    Wire,
)
from .store import sha256_bytes


class ExtractionBundle(Wire):
    """Strict schema returned by the isolated LLM literature extractor."""

    source_pmid: str
    evidence_items: list[EvidenceItem]
    cases: list[CaseFamilyRecord]


_DETERMINISTIC_CRITERIA = {"BA1", "BS1", "PM2", "PM2_SUPPORTING", "PP3", "BP4"}
QUOTE_ALLELE_MISMATCH = "QUOTE_ALLELE_MISMATCH"
PM3_PHASE_UNCONFIRMED = "PHASE_UNCONFIRMED_AWAITING_INDEPENDENT_EVIDENCE"
PS4_NORMAL_PHENOTYPE_CONFLICT = "PS4_NORMAL_PHENOTYPE_CONFLICT"
PS3_ASSAY_VERIFICATION_REQUIRED = "PS3_ASSAY_VERIFICATION_REQUIRED"
PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED = "PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED"
PS3_VARIANT_SUMMARY_NOT_ADMISSIBLE = "PS3_VARIANT_SUMMARY_NOT_ADMISSIBLE"
PS3_MISSING_EXPERIMENTAL_CONTROLS = "PS3_MISSING_EXPERIMENTAL_CONTROLS"
PS3_PS4_PP4_SAME_QUOTE_CONFLICT = "PS3_PP4_SAME_QUOTE_CONFLICT"
PP4_DUAL_GENE_UNCONFIRMED_PHASE = "PP4_DUAL_GENE_UNCONFIRMED_PHASE"

_CDNA_POSITION = r"(?:-?|\*)\d+(?:[+-]\d+)?"
_CDNA_MENTION = re.compile(
    r"(?<![\w.])(?:(?P<transcript>(?:[NX][MR]_\d+|ENST\d+)(?:\.\d+)?)"
    r"(?:\s*\([A-Z0-9-]+\))?\s*:\s*)?c\.\s*\(?\s*"
    rf"(?P<change>{_CDNA_POSITION}(?:\s*_\s*{_CDNA_POSITION})?\s*"
    r"(?:[ACGT]+\s*>\s*[ACGT]+|delins\s*[ACGT]+|(?:del|dup|ins|inv)[ACGT\d]*|=))"
    r"(?![\w>=+*])",
    re.IGNORECASE,
)
_GENOMIC_MENTION = re.compile(
    r"(?<![\w.])(?:grch38:chr(?P<chrom>\d+):(?P<pos>\d+):(?P<change>[acgt]+>[acgt]+)"
    r"|(?P<acc>nc_000012\.\d+):g\.(?P<hgvs_pos>\d+)(?P<hgvs_change>[acgt]+>[acgt]+))(?![\w>=])"
)
_RSID_MENTION = re.compile(r"\brs\d+\b")
_AMINO_ACID = rf"(?:{'|'.join(AA3_TO_AA1)}|[ACDEFGHIKLMNPQRSTVWY])"
_PROTEIN_MENTION = re.compile(
    rf"(?<![\w.])(?:p\.\s*\(?\s*)?(?P<change>{_AMINO_ACID}\s*\d+"
    rf"(?:\s*_\s*{_AMINO_ACID}\s*\d+)?\s*"
    rf"(?:(?:{_AMINO_ACID}|[=*X])(?:fs(?:Ter|\*|X)?\d*)?|fs(?:Ter|\*|X)?\d*|delins[A-Z]+|del|dup))"
    r"(?![\w*=])",
    re.IGNORECASE,
)
_QUOTA_FAILURE_MARKERS = (
    "insufficient_user_quota",
    "insufficient quota",
    "quota exhausted",
    "quota_exhausted",
    "quota exceeded",
    "quota_exceeded",
    "out of quota",
    "quota depleted",
    "额度不足",
    "余额不足",
)


def _quota_failure_code(exc: Exception) -> str | None:
    """Recognize explicit quota exhaustion from permission/403 API failures."""
    is_forbidden = getattr(exc, "status_code", None) == 403 or type(exc).__name__ == "PermissionDeniedError"
    if not is_forbidden:
        return None

    parts = [str(exc), str(getattr(exc, "code", "")), str(getattr(exc, "body", ""))]
    message = " ".join(parts).casefold()
    matching_marker = next(
        (marker for marker in _QUOTA_FAILURE_MARKERS if marker in message),
        None,
    )
    if matching_marker is None:
        return None
    if matching_marker == "insufficient_user_quota":
        return "insufficient_user_quota"
    return "QUOTA_EXHAUSTED"


def _normalized_quote_text(text: str) -> str:
    """Normalize whitespace and punctuation for conservative quote matching."""
    return " ".join(re.findall(r"[a-z0-9]+", text.casefold()))


def _has_supported_quote(quote: str, passage_text: str) -> bool:
    normalized_quote = _normalized_quote_text(quote)
    normalized_passage = _normalized_quote_text(passage_text)
    if not normalized_quote:
        return False
    if normalized_quote in normalized_passage:
        return True

    quote_tokens = normalized_quote.split()
    passage_tokens = normalized_passage.split()
    if not quote_tokens or not passage_tokens:
        return False

    longest_contiguous_match = 0
    for passage_start in range(len(passage_tokens)):
        for quote_start in range(len(quote_tokens)):
            match_length = 0
            while (
                passage_start + match_length < len(passage_tokens)
                and quote_start + match_length < len(quote_tokens)
                and passage_tokens[passage_start + match_length]
                == quote_tokens[quote_start + match_length]
            ):
                match_length += 1
            longest_contiguous_match = max(longest_contiguous_match, match_length)
    return longest_contiguous_match / len(quote_tokens) >= 0.6


def _variant_text(text: str) -> str:
    return re.sub(r"\s*([>=])\s*", r"\1", " ".join(text.casefold().replace("→", ">").split()))


_VariantMention = tuple[int, int, bool]


def _allele_mentions(text: str, allele: NormalizedAllele) -> tuple[list[_VariantMention], list[_VariantMention]]:
    """Match whole variant tokens. A shared rsID alone cannot identify an allele."""
    transcripts = {allele.canonical_transcript.casefold(), allele.canonical_ensembl_transcript.casefold()}
    transcripts |= {transcript.split(".", 1)[0] for transcript in transcripts}
    target_cdna = _variant_text(allele.canonical_hgvs_c or "").removeprefix("c.")
    nucleotide = [
        (
            *match.span("change"),
            re.sub(r"\s+", "", match["change"]) == target_cdna
            and (not match["transcript"] or match["transcript"] in transcripts),
        )
        for match in _CDNA_MENTION.finditer(text)
    ]
    chrom = (allele.grch38_chrom or "").removeprefix("chr")
    change = f"{allele.grch38_ref}>{allele.grch38_alt}".casefold()
    for match in _GENOMIC_MENTION.finditer(text):
        span = match.span()
        if match["chrom"]:
            matches = (match["chrom"], match["pos"], match["change"]) == (chrom, str(allele.grch38_pos), change)
        else:
            matches = (match["acc"], match["hgvs_pos"], match["hgvs_change"]) == (
                "nc_000012.12" if chrom == "12" else None, str(allele.grch38_pos), change
            )
        nucleotide.append((*span, matches))
    protein_aliases = {
        re.sub(r"[\s()]", "", _variant_text(alias).removeprefix("p."))
        for alias in generate_search_aliases(allele)
    }
    protein = [
        (*match.span("change"), re.sub(r"\s+", "", match["change"]) in protein_aliases)
        for match in _PROTEIN_MENTION.finditer(text)
    ]
    return nucleotide, protein


def _quote_identifies_allele(
    item: EvidenceItem,
    allele: NormalizedAllele,
    passage_text: str,
    source_locator: str,
    *,
    table_row_text: str | None,
) -> bool:
    # Slices include column headers for the extractor. Only the actual row can bind a claim.
    if table_row_text is not None:
        passage_text = table_row_text
    quote = _variant_text(item.verbatim_quote or "")
    passage = _variant_text(passage_text)
    if not quote or quote not in passage:
        return False

    quote_cdna, quote_protein = _allele_mentions(quote, allele)
    passage_cdna, passage_protein = _allele_mentions(passage, allele)
    if quote_cdna or quote_protein:
        # Use full tokens in the source too, so cutting a longer allele or transcript
        # qualifier out of the quote can't manufacture a target match.
        mentions = passage_cdna if quote_cdna else passage_protein
        if not quote_cdna and table_row_text is not None and passage_cdna:
            if not any(matches for _, _, matches in passage_cdna):
                return False
        return any(
            matches and occurrence.start() <= start and end <= occurrence.end()
            for occurrence in re.finditer(re.escape(quote), passage)
            for start, end, matches in mentions
        )

    # An exact locator on the candidate binds a quote to this verified, single-allele row.
    # A paragraph locator or an extractor-supplied case allele list is not that binding.
    if table_row_text is None or not source_locator.strip() or item.source_locator.strip() != source_locator.strip():
        return False
    if any(rsid != (allele.rsid or "").casefold() for rsid in _RSID_MENTION.findall(quote)):
        return False
    row_mentions = passage_cdna + passage_protein
    return bool(row_mentions) and all(matches for _, _, matches in row_mentions)


def verify_extraction_bundle(
    bundle: ExtractionBundle,
    *,
    passage_text: str,
    source_locator: str,
    target_allele: NormalizedAllele | None = None,
    target_allele_key: str | None = None,
    table_row_text: str | None = None,
    held_evidence: list[EvidenceItem] | None = None,
) -> tuple[ExtractionBundle, list[str]]:
    """Return passage-verified candidates and send hard-gate exclusions to review."""
    if target_allele is None:
        if target_allele_key is None:
            raise ValueError("A target allele is required to verify literature evidence")
        transcript, _, hgvs = target_allele_key.partition(":")
        target_allele = NormalizedAllele(allele_key=target_allele_key)
        if transcript == target_allele.canonical_transcript and hgvs.startswith("c."):
            target_allele.canonical_hgvs_c = hgvs
    elif target_allele_key is not None and target_allele_key != target_allele.allele_key:
        raise ValueError("Target allele and target allele key disagree")
    target_allele_key = target_allele.allele_key
    verified_evidence: list[EvidenceItem] = []
    warnings: list[str] = []

    for index, item in enumerate(bundle.evidence_items):
        rejection: str | None = None
        criterion_code = item.code.strip().upper()
        criterion_base = criterion_code.split("_", maxsplit=1)[0]
        if item.allele_key != target_allele_key:
            rejection = "ALLELE_KEY_MISMATCH"
        elif criterion_code in _DETERMINISTIC_CRITERIA or criterion_base in {
            "BA1",
            "BS1",
            "PM2",
            "PP3",
            "BP4",
        }:
            rejection = "DETERMINISTIC_CRITERION_OWNED_BY_ADAPTER"
        elif item.category == "DATABASE_LABEL":
            rejection = "DATABASE_LABEL_NOT_EXTRACTABLE_SCORING_EVIDENCE"
        elif item.source_pmid and item.source_pmid != bundle.source_pmid:
            rejection = "SOURCE_PMID_MISMATCH"
        elif item.source_locator.strip() and item.source_locator.strip() != source_locator.strip():
            rejection = "SOURCE_LOCATOR_MISMATCH"
        elif not item.verbatim_quote or not item.verbatim_quote.strip():
            rejection = "EMPTY_VERBATIM_QUOTE"
        elif not _has_supported_quote(item.verbatim_quote, passage_text):
            rejection = "VERBATIM_QUOTE_NOT_SUPPORTED_BY_PASSAGE"

        updates: dict[str, Any] = {"adopted": None, "exclusion_reason": None}
        unconfirmed_pm3 = item.is_unconfirmed_pm3
        quote_mismatch = item.category != "DATABASE_LABEL" and (
            not _quote_identifies_allele(
                item, target_allele, passage_text, source_locator, table_row_text=table_row_text
            )
        )
        if quote_mismatch or unconfirmed_pm3:
            reason = QUOTE_ALLELE_MISMATCH if quote_mismatch else PM3_PHASE_UNCONFIRMED
            if held_evidence is not None:
                held_evidence.append(item.model_copy(update={
                    "adopted": False,
                    "exclusion_reason": reason,
                    "depends_on_unconfirmed_phase": unconfirmed_pm3 or item.depends_on_unconfirmed_phase,
                }))
            elif rejection is None:
                rejection = reason

        if rejection:
            warnings.append(f"EVIDENCE_REJECTED[{index}]:{rejection}:{item.evidence_id}")
            continue
        if quote_mismatch or unconfirmed_pm3:
            continue
        if not item.source_locator.strip():
            updates["source_locator"] = source_locator
        if not item.source_pmid:
            updates["source_pmid"] = bundle.source_pmid
        verified_evidence.append(item.model_copy(update=updates))

    accepted_cases: list[CaseFamilyRecord] = []
    for index, case in enumerate(bundle.cases):
        if not case.case_uid.strip():
            warnings.append(f"CASE_REJECTED[{index}]:MISSING_CASE_UID")
        elif not case.source_pmid or not case.source_pmid.strip():
            warnings.append(f"CASE_REJECTED[{index}]:MISSING_SOURCE_PMID:{case.case_uid}")
        elif case.source_pmid != bundle.source_pmid:
            warnings.append(f"CASE_REJECTED[{index}]:SOURCE_PMID_MISMATCH:{case.case_uid}")
        elif target_allele_key not in case.allele_keys:
            warnings.append(f"CASE_REJECTED[{index}]:TARGET_ALLELE_NOT_LISTED:{case.case_uid}")
        elif case.source_locator.strip() and case.source_locator.strip() != source_locator.strip():
            warnings.append(f"CASE_REJECTED[{index}]:SOURCE_LOCATOR_MISMATCH:{case.case_uid}")
        else:
            if not case.source_locator.strip():
                case = case.model_copy(update={"source_locator": source_locator})
            accepted_cases.append(case)

    return (
        bundle.model_copy(update={"evidence_items": verified_evidence, "cases": accepted_cases}),
        warnings,
    )


def _contains_2b_subtype_label(value: str | None) -> bool:
    if not value:
        return False
    normalized = value.replace("_", " ").replace("-", " ")
    return bool(
        re.search(
            r"\b(?:type\s*2b|vwd\s*2b|von\s+willebrand(?:\s+disease)?\s+2b)\b",
            normalized,
            flags=re.IGNORECASE,
        )
    )


def _case_has_2b_specificity(case: CaseFamilyRecord, passage_text: str) -> bool:
    """Require extracted case data and its passage to support a VWD 2B feature."""
    if _contains_2b_subtype_label(case.author_final_subtype) or _contains_2b_subtype_label(
        case.lab_phenotype
    ):
        if _contains_2b_subtype_label(passage_text):
            return True

    passage_has_ripa = bool(
        re.search(
            r"\b(?:ripa|ldipa|hdipa|ld[-\s]?ripa|hd[-\s]?ripa|"
            r"ristocetin(?:[-\s]+induced)?[-\s]+platelet(?:[-\s]+agglutination)?)\b",
            passage_text,
            flags=re.IGNORECASE,
        )
    )
    if passage_has_ripa:
        for lab in case.labs:
            lab_text = " ".join(
                part for part in (lab.assay_name, lab.method, lab.text_value) if part
            )
            if lab.status == "OBSERVED" and re.search(
                r"\b(?:ripa|ldipa|hdipa|ristocetin)\b", lab_text, flags=re.IGNORECASE
            ):
                return True

    passage_has_multimer = bool(re.search(r"\bmultimers?\b", passage_text, re.IGNORECASE))
    if passage_has_multimer:
        for lab in case.labs:
            lab_text = " ".join(
                part for part in (lab.assay_name, lab.method, lab.text_value) if part
            )
            if lab.status == "OBSERVED" and re.search(r"\bmultimers?\b", lab_text, re.IGNORECASE):
                return True
        for result in case.multimer_results:
            if result.status == "OBSERVED" and (
                result.hmwm_status != "MISSING" or bool(result.raw_text)
            ):
                return True

    return False


_MULTIPLE_COUNT_WORDS = r"(?:2|two|3|three|4|four|5|five|6|six|7|seven|8|eight|9|nine|\d{2,})"
_FAMILY_RELATION_TERMS = (
    r"father|mother|parent|brother|sister|sibling|son|daughter|offspring|"
    r"grandparent|grandmother|grandfather|uncle|aunt|relative|family\s+member"
)


def _has_multiple_affected_family_members(text: str) -> bool:
    count_phrase = re.search(
        rf"\b{_MULTIPLE_COUNT_WORDS}\s+affected\s+"
        r"(?:family\s+members?|relatives?|individuals?|siblings?|meioses)\b",
        text,
        flags=re.IGNORECASE,
    )
    paired_relatives = re.search(
        rf"\baffected\s+(?P<first>{_FAMILY_RELATION_TERMS})\s*(?:,|and|/)\s*"
        rf"affected\s+(?P<second>{_FAMILY_RELATION_TERMS})\b",
        text,
        flags=re.IGNORECASE,
    )
    return bool(count_phrase or paired_relatives)


def _pp1_family_evidence_is_sufficient(
    item: EvidenceItem,
    cases: list[CaseFamilyRecord],
) -> bool:
    quote = item.verbatim_quote or ""
    has_family_evidence = bool(
        re.search(
            rf"\b(?:co[- ]?segregat\w*|segregat\w*|pedigree|meioses?|"
            rf"family\s+members?|affected\s+relatives?|{_FAMILY_RELATION_TERMS})\b",
            quote,
            flags=re.IGNORECASE,
        )
    )
    matching_family_case = any(
        case.source_locator.strip() == item.source_locator.strip()
        and item.allele_key in case.allele_keys
        and case.granularity == "FAMILY_LEVEL"
        and bool(case.family_id and case.family_id.strip())
        for case in cases
    )
    return (
        _has_multiple_affected_family_members(quote)
        and has_family_evidence
        and matching_family_case
    )


def _has_multiple_independent_probands(text: str) -> bool:
    number_words = {
        "two": 2,
        "three": 3,
        "four": 4,
        "five": 5,
        "six": 6,
        "seven": 7,
        "eight": 8,
        "nine": 9,
    }

    direct_count = re.search(
        rf"\b(?P<count>{_MULTIPLE_COUNT_WORDS})\s+"
        r"(?:(?:independent|unrelated)\s+)?"
        r"(?:index\s+cases?|ics?|probands?|cases?|patients?|families|individuals?)\b",
        text,
        flags=re.IGNORECASE,
    )
    if direct_count:
        raw_count = direct_count.group("count").casefold()
        numeric_count = int(raw_count) if raw_count.isdigit() else number_words.get(raw_count, 0)
        is_independent = bool(
            re.search(r"\b(?:independent|unrelated|index\s+cases?|ics?|probands?)\b", text, re.IGNORECASE)
        )
        if numeric_count >= 2 and is_independent:
            return True

    table_count = re.search(
        rf"\b(?:no\.?\s+of|number\s+of)\s+(?:independent\s+)?"
        rf"(?:index\s+cases?|ics?|probands?|families)\b[^|:\n]{{0,80}}"
        rf"(?:[|:]\s*|\s+)(?P<count>{_MULTIPLE_COUNT_WORDS})\b",
        text,
        flags=re.IGNORECASE,
    )
    if table_count:
        raw_count = table_count.group("count").casefold()
        numeric_count = int(raw_count) if raw_count.isdigit() else number_words.get(raw_count, 0)
        return numeric_count >= 2

    if re.search(r"\bcase[- ]control\b", text, re.IGNORECASE):
        return bool(
            re.search(rf"\b{_MULTIPLE_COUNT_WORDS}\s+(?:cases?|patients?|controls?)\b", text, re.IGNORECASE)
            and re.search(r"\bcontrols?\b", text, re.IGNORECASE)
        )
    return False


def _ps4_case_evidence_is_sufficient(
    item: EvidenceItem,
    cases: list[CaseFamilyRecord],
) -> bool:
    if _has_multiple_independent_probands(item.verbatim_quote or ""):
        return True

    matching_cases = [
        case
        for case in cases
        if case.source_locator.strip() == item.source_locator.strip()
        and item.allele_key in case.allele_keys
    ]
    distinct_case_ids = {case.case_uid.strip() for case in matching_cases if case.case_uid.strip()}
    distinct_families = {case.family_id.strip() for case in matching_cases if case.family_id and case.family_id.strip()}
    distinct_patients = {case.patient_id.strip() for case in matching_cases if case.patient_id and case.patient_id.strip()}
    return len(distinct_case_ids) >= 2 and (len(distinct_families) >= 2 or len(distinct_patients) >= 2)


_NORMAL_PHENOTYPE_RE = re.compile(
    r"(?:\(\s*near\s*\)\s*normal|\bnear[-\s]?normal\b|"
    r"\bnormal\s+laboratory\s+phenotype\b|"
    r"\bnormal\s+(?:laboratory|clinical)\s+(?:profile|findings?)\b|"
    r"\bnormal\s+(?:laboratory\s+)?phenotype\b)",
    flags=re.IGNORECASE,
)

_EXPERIMENTAL_DESIGN_RE = re.compile(
    r"\b(?:in\s+vitro|recombinant|express(?:ion|ed)?|transfect(?:ion|ed)?|"
    r"site[-\s]directed\s+mutagenesis|variant\s+construct|purified\s+protein|"
    r"cell[-\s]based)\b",
    flags=re.IGNORECASE,
)
_FUNCTIONAL_READOUT_RE = re.compile(
    r"\b(?:binding\s+(?:assay|kinetics|affinity)|functional\s+assay|"
    r"activity\s+assay|platelet\s+binding|collagen\s+binding|"
    r"factor\s+viii\s+binding|protein\s+secretion|multimer\s+assembly|"
    r"western\s+blot|flow\s+cytometry|biolayer\s+interferometry|"
    r"surface\s+plasmon\s+resonance)\b",
    flags=re.IGNORECASE,
)
_EXPERIMENTAL_CONTROL_RE = re.compile(
    r"\b(?:wild[-\s]?type|wt\b|controls?|reference\s+(?:construct|protein|sample)|"
    r"empty\s+vector|mock[-\s]?transfect(?:ed|ion)|negative\s+control|positive\s+control)\b",
    flags=re.IGNORECASE,
)
_NON_VWF_VARIANT_RE = re.compile(
    r"\b(?:F5|factor\s+V|CFH|CFI|CD46|MCP|DGKE|GP1BA|ADAMTS13|"
    r"SERPINC1|PROC|PROS1|F2|FGA|FGB|FGG)\b[^.;]{0,100}\b(?:c\.|p\.)"
    r"|\b(?:c\.[^\s,;/]+|p\.[^\s,;/]+)[^.;]{0,100}\b(?:F5|factor\s+V|CFH|CFI|"
    r"CD46|MCP|DGKE|GP1BA|ADAMTS13|SERPINC1|PROC|PROS1|F2|FGA|FGB|FGG)\b",
    flags=re.IGNORECASE,
)


def _normalized_quote_key(value: str | None) -> str:
    return " ".join(re.findall(r"[a-z0-9]+", (value or "").casefold()))


def _ps3_gate_reason(item: EvidenceItem) -> str | None:
    quote = item.verbatim_quote or ""
    lowered = quote.casefold()
    if item.granularity == "VARIANT_SUMMARY":
        return PS3_VARIANT_SUMMARY_NOT_ADMISSIBLE
    if "in silico" in lowered:
        return PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED
    if not _EXPERIMENTAL_DESIGN_RE.search(quote) or not _FUNCTIONAL_READOUT_RE.search(quote):
        return PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED
    if item.functional_controls_adequate is not True or not _EXPERIMENTAL_CONTROL_RE.search(quote):
        return PS3_MISSING_EXPERIMENTAL_CONTROLS
    return None


def _gate_reason(
    item: EvidenceItem,
    quote_conflicts: set[tuple[str, str, str]],
    default_source_pmid: str,
) -> str | None:
    code = item.code.strip().upper()
    quote_key = _normalized_quote_key(item.verbatim_quote)
    conflict_key = (item.allele_key, item.source_pmid or default_source_pmid, quote_key)
    if code in {"PS3", "PP4"} and conflict_key in quote_conflicts:
        return PS3_PS4_PP4_SAME_QUOTE_CONFLICT
    if code == "PS4" and _NORMAL_PHENOTYPE_RE.search(item.verbatim_quote or ""):
        return PS4_NORMAL_PHENOTYPE_CONFLICT
    if code == "PS3":
        return _ps3_gate_reason(item)
    if code == "PP4" and item.phase_status == "UNCONFIRMED" and _NON_VWF_VARIANT_RE.search(item.verbatim_quote or ""):
        return PP4_DUAL_GENE_UNCONFIRMED_PHASE
    return None


def prepare_bundle_for_06a(
    bundle: ExtractionBundle,
    *,
    pmcid: str,
    disease_subtype: str,
    passage_text: str,
) -> tuple[ExtractionBundle, list[EvidenceItem], list[EvidenceItem]]:
    """Normalize verified evidence and gate PP1, PS4, and VWD 2B PP4.

    The returned bundle retains held items for audit. Only scoreable evidence
    should be passed into the deterministic 06A engine.
    """
    normalized_cases: list[CaseFamilyRecord] = []
    for case in bundle.cases:
        suffix = case.case_uid.strip()
        prefixes = [
            f"PMID{bundle.source_pmid}_",
            f"PMID_{bundle.source_pmid}_",
            f"{bundle.source_pmid}_",
            f"PMCID:{pmcid}_",
            f"{pmcid}_",
        ]
        changed = True
        while changed:
            changed = False
            for prefix in prefixes:
                if suffix.casefold().startswith(prefix.casefold()):
                    suffix = suffix[len(prefix):]
                    changed = True
        suffix = suffix.strip(" _") or f"CASE_{sha256_bytes(case.source_locator.encode())[:12]}"
        normalized_cases.append(
            case.model_copy(
                update={
                    "case_uid": f"{pmcid}_{suffix}",
                    "cohort_id": pmcid,
                }
            )
        )

    normalized_evidence: list[EvidenceItem] = []
    scoreable_items: list[EvidenceItem] = []
    held_items: list[EvidenceItem] = []
    requires_2b_specificity = disease_subtype == "VWD_2B"
    quote_code_groups: dict[tuple[str, str, str], set[str]] = {}
    for candidate in bundle.evidence_items:
        candidate_code = candidate.code.strip().upper()
        quote_key = _normalized_quote_key(candidate.verbatim_quote)
        if candidate_code not in {"PS3", "PP4"} or not quote_key:
            continue
        group_key = (candidate.allele_key, candidate.source_pmid or bundle.source_pmid, quote_key)
        quote_code_groups.setdefault(group_key, set()).add(candidate_code)
    quote_conflicts = {
        group_key for group_key, codes in quote_code_groups.items() if {"PS3", "PP4"}.issubset(codes)
    }

    for item in bundle.evidence_items:
        updates: dict[str, Any] = {"adopted": None, "exclusion_reason": None}
        if item.code.strip().upper() == "PP4":
            updates["dedup_entity_key"] = f"{item.allele_key}|PP4"
        if item.is_unconfirmed_pm3:
            updates.update(
                adopted=False,
                exclusion_reason=PM3_PHASE_UNCONFIRMED,
                depends_on_unconfirmed_phase=True,
            )
            held_item = item.model_copy(update=updates)
            normalized_evidence.append(held_item)
            held_items.append(held_item)
            continue
        normalized_item = item.model_copy(update=updates)

        code = normalized_item.code.strip().upper()
        admission_reason = _gate_reason(normalized_item, quote_conflicts, bundle.source_pmid)
        if admission_reason:
            normalized_item = normalized_item.model_copy(update={
                "adopted": False,
                "exclusion_reason": admission_reason,
            })
            held_items.append(normalized_item)
        elif code == "PP1" and not _pp1_family_evidence_is_sufficient(normalized_item, normalized_cases):
            normalized_item = normalized_item.model_copy(
                update={
                    "adopted": False,
                    "exclusion_reason": "PP1_REQUIRES_FAMILY_LEVEL_COSEGREGATION_OF_MULTIPLE_AFFECTED_MEMBERS",
                }
            )
            held_items.append(normalized_item)
        elif code == "PS4" and not _ps4_case_evidence_is_sufficient(normalized_item, normalized_cases):
            normalized_item = normalized_item.model_copy(
                update={
                    "adopted": False,
                    "exclusion_reason": "PS4_REQUIRES_MULTIPLE_INDEPENDENT_PROBANDS_OR_CASE_CONTROL_SUPPORT",
                }
            )
            held_items.append(normalized_item)
        elif requires_2b_specificity and code == "PP4":
            supporting_cases = [
                case
                for case in normalized_cases
                if case.source_locator == normalized_item.source_locator
                and normalized_item.allele_key in case.allele_keys
            ]
            if not any(_case_has_2b_specificity(case, passage_text) for case in supporting_cases):
                normalized_item = normalized_item.model_copy(
                    update={
                        "adopted": False,
                        "exclusion_reason": "PP4_REQUIRES_VWD_2B_SPECIFIC_PHENOTYPE_EVIDENCE",
                    }
                )
                held_items.append(normalized_item)
            else:
                scoreable_items.append(normalized_item)
        else:
            scoreable_items.append(normalized_item)
        normalized_evidence.append(normalized_item)

    normalized_bundle = bundle.model_copy(
        update={
            "evidence_items": normalized_evidence,
            "cases": normalized_cases,
        }
    )
    return normalized_bundle, scoreable_items, held_items


def deduplicate_cases(cases: list[CaseFamilyRecord]) -> list[CaseFamilyRecord]:
    """Deduplicate repeated sightings of the same case across sub-tables/papers.

    Example (UC-10): BRNO-VWD Appendix A Family 38 Case 83 appears in both
    Type 1 family context and Type 3 sub-table (marked with £). We merge the
    duplicate rows for the same `case_uid` while retaining all source locators,
    and keep distinct patients (Cases 81, 82, 83) strictly separate.
    """
    merged: dict[str, CaseFamilyRecord] = {}
    for case in cases:
        if case.case_uid not in merged:
            merged[case.case_uid] = case.model_copy(deep=True)
            continue
        existing = merged[case.case_uid]
        locators = list(
            dict.fromkeys(
                [existing.source_locator, *existing.merged_duplicate_locators, case.source_locator]
            )
        )
        # Prefer richer labs / multimer / final subtype without overwriting non-empty fields
        new_labs = list(existing.labs)
        existing_assays = {(l.assay_name, l.status) for l in new_labs}
        for lab in case.labs:
            if (lab.assay_name, lab.status) not in existing_assays:
                new_labs.append(lab)
        new_mm = list(existing.multimer_results)
        existing_mm = {m.assay_method for m in new_mm}
        for mm in case.multimer_results:
            if mm.assay_method not in existing_mm:
                new_mm.append(mm)

        merged[case.case_uid] = existing.model_copy(
            update={
                "labs": new_labs,
                "multimer_results": new_mm,
                "merged_duplicate_locators": [loc for loc in locators if loc != existing.source_locator],
                "cross_paper_overlap_ids": list(
                    dict.fromkeys([*existing.cross_paper_overlap_ids, *case.cross_paper_overlap_ids])
                ),
                "lab_phenotype": existing.lab_phenotype or case.lab_phenotype,
                "author_final_subtype": existing.author_final_subtype or case.author_final_subtype,
            }
        )
    return list(merged.values())


def extract_from_text_with_llm(
    *,
    call_key: str,
    source_pmid: str,
    allele_key: str,
    passage_text: str,
    source_locator: str = "",
    route: GatewayRouteSpec | None = None,
    execute: bool = False,
    max_retries: int = 1,
    receipt_sink: list[TechnicalCallReceipt] | None = None,
) -> tuple[ExtractionBundle | None, TechnicalCallReceipt]:
    """Extract structured candidate evidence/cases from literature text.

    In default (`execute=False`) mode, returns `(None, DRY_RUN receipt)` without
    making any network request.
    """
    if max_retries < 0:
        raise ValueError("max_retries must be zero or greater")
    repair_limit = min(max_retries, 1)
    schema_text = json.dumps(ExtractionBundle.model_json_schema(), ensure_ascii=False, indent=2)
    system_prompt = (
        "You are a precision biomedical evidence extractor for VWF/VWD. Extract only "
        "primary patient/family observations and primary functional, segregation, or "
        "case-level observations explicitly stated in the supplied passage. For each "
        "CaseFamilyRecord preserve exact laboratory values and units, ratios, multimer "
        "results, zygosity, and phase when present. Legal LabMeasurement assay_name values "
        "include VWF:Ag, VWF:RCo, VWF:GPIbM, VWF:GPIbR, VWF:GPIb, VWF:CB, FVIII:C, "
        "VWFpp, VWFpp/VWF:Ag, VWF:FVIIIB, LD-RIPA, HD-RIPA, DDAVP_1H_4H_CLEARANCE, "
        "PLATELET_COUNT, and OTHER. For aliases such as VWF:Ac or VWF:Act and ratios "
        "such as VWF:RCo/VWF:Ag, VWF:CB/VWF:Ag, or VWF:Act/VWF:Ag, use OTHER and "
        "preserve the exact original label in assay_name_raw or method. Do not use any "
        "other assay_name values. Candidate EvidenceItem codes may "
        "include PS3, PS4, PP1, PP4, PM3, and BS4 when the passage supports them. "
        "Never emit BA1, BS1, PM2, PM2_Supporting, PP3, BP4, or DATABASE_LABEL. "
        "Never calculate ACMG/ClinGen classifications, Tavtigian points, or VWD subtype "
        "thresholds. Copy each verbatim_quote exactly from passage_text, and copy the "
        "exact source_locator supplied with the passage. Return one JSON object matching "
        "this exact Pydantic schema, with no extra keys:\n"
        f"{schema_text}"
    )
    base_payload: dict[str, Any] = {
        "source_pmid": source_pmid,
        "target_allele_key": allele_key,
        "source_locator": source_locator,
        "passage_text": passage_text,
    }
    user_payload = json.dumps(base_payload, ensure_ascii=False)
    req_hash = sha256_bytes((system_prompt + "\n" + user_payload).encode("utf-8"))
    model_name = route.model_name if route else "deterministic-dry-run"

    def emit(receipt: TechnicalCallReceipt) -> None:
        if receipt_sink is not None:
            receipt_sink.append(receipt)

    if not execute:
        receipt = TechnicalCallReceipt(
            call_key=call_key,
            stage="EXTRACT_STRUCTURED_EVIDENCE",
            status="DRY_RUN",
            requested_model=model_name,
            request_sha256=req_hash,
        )
        emit(receipt)
        return None, receipt

    if route is None:
        receipt = TechnicalCallReceipt(
            call_key=call_key,
            stage="EXTRACT_STRUCTURED_EVIDENCE",
            status="TECHNICAL_UNSCORED",
            requested_model=model_name,
            request_sha256=req_hash,
            error_code="MISSING_GATEWAY_ROUTE",
            error_message="Live execution was requested without a GatewayRouteSpec.",
        )
        emit(receipt)
        return None, receipt

    if "dashscope" in route.base_url.lower():
        raise ValueError("POLICY_VIOLATION: DashScope endpoint is prohibited; use configured gateway.")

    api_key = os.environ.get(route.api_key_env)
    if not api_key:
        receipt = TechnicalCallReceipt(
            call_key=call_key,
            stage="EXTRACT_STRUCTURED_EVIDENCE",
            status="TECHNICAL_UNSCORED",
            requested_model=route.model_name,
            request_sha256=req_hash,
            error_code="MISSING_API_KEY_ENV",
            error_message=f"Environment variable {route.api_key_env} is not set.",
        )
        emit(receipt)
        return None, receipt

    t0 = time.monotonic()
    active_call_key = call_key
    active_request_hash = req_hash
    try:
        from openai import OpenAI  # type: ignore[import-not-found]

        client = OpenAI(
            api_key=api_key,
            base_url=route.base_url,
            timeout=route.timeout_seconds,
            max_retries=0,
        )
        repair_error: str | None = None
        for attempt in range(repair_limit + 1):
            attempt_key = call_key if attempt == 0 else f"{call_key}:repair1"
            active_call_key = attempt_key
            attempt_payload = dict(base_payload)
            if repair_error is not None:
                attempt_payload["invalid_response"] = raw_content
                attempt_payload["validation_error"] = repair_error
            attempt_user_payload = json.dumps(attempt_payload, ensure_ascii=False)
            attempt_hash = sha256_bytes(
                (system_prompt + "\n" + attempt_user_payload).encode("utf-8")
            )
            active_request_hash = attempt_hash
            request_options: dict[str, Any] = {}
            if route.model_name.lower().startswith("deepseek-v4"):
                request_options["extra_body"] = {"thinking": {"type": "disabled"}}
            resp = client.chat.completions.create(
                model=route.model_name,
                temperature=route.temperature,
                max_tokens=route.max_tokens,
                response_format={"type": "json_object"},
                messages=[
                    {"role": "system", "content": system_prompt},
                    {"role": "user", "content": attempt_user_payload},
                ],
                **request_options,
            )
            choice = resp.choices[0]
            raw_content = choice.message.content or ""
            resp_hash = sha256_bytes(raw_content.encode("utf-8"))
            elapsed = round(time.monotonic() - t0, 3)
            usage = getattr(resp, "usage", None)
            usage_details = getattr(usage, "completion_tokens_details", None)
            prompt_tokens = getattr(usage, "prompt_tokens", None)
            completion_tokens = getattr(usage, "completion_tokens", None)
            reasoning_tokens = getattr(usage_details, "reasoning_tokens", None)
            if reasoning_tokens is None:
                reasoning_tokens = getattr(usage, "reasoning_tokens", None)
            try:
                bundle = ExtractionBundle.model_validate_json(raw_content)
            except ValidationError as ve:
                repair_error = str(ve)
                receipt = TechnicalCallReceipt(
                    call_key=attempt_key,
                    stage="EXTRACT_STRUCTURED_EVIDENCE",
                    status="SCHEMA_REJECTED",
                    requested_model=route.model_name,
                    reported_model=getattr(resp, "model", None),
                    request_sha256=attempt_hash,
                    response_sha256=resp_hash,
                    finish_reason=choice.finish_reason,
                    prompt_tokens=prompt_tokens,
                    completion_tokens=completion_tokens,
                    reasoning_tokens=reasoning_tokens,
                    error_code="PYDANTIC_VALIDATION_ERROR",
                    error_message=repair_error[:500],
                    elapsed_seconds=elapsed,
                )
                emit(receipt)
                if attempt >= repair_limit:
                    return None, receipt
                continue

            receipt = TechnicalCallReceipt(
                call_key=attempt_key,
                stage="EXTRACT_STRUCTURED_EVIDENCE",
                status="COMPLETE",
                requested_model=route.model_name,
                reported_model=getattr(resp, "model", None),
                request_sha256=attempt_hash,
                response_sha256=resp_hash,
                finish_reason=choice.finish_reason,
                prompt_tokens=prompt_tokens,
                completion_tokens=completion_tokens,
                reasoning_tokens=reasoning_tokens,
                elapsed_seconds=elapsed,
            )
            emit(receipt)
            return bundle, receipt

        raise RuntimeError("LLM extraction retry loop ended without a response")
    except Exception as exc:  # noqa: BLE001
        quota_error_code = _quota_failure_code(exc)
        error_code = type(exc).__name__
        error_message = redact_secret_values(str(exc))
        if error_code in {"APIConnectionError", "APITimeoutError"} and exc.__cause__ is not None:
            # Preserve transport diagnostics without serializing SDK request objects or headers.
            error_message += f" Transport cause: {type(exc.__cause__).__name__}."
        receipt = TechnicalCallReceipt(
            call_key=active_call_key,
            stage="EXTRACT_STRUCTURED_EVIDENCE",
            status="QUOTA_BLOCKED" if quota_error_code else "TECHNICAL_UNSCORED",
            requested_model=route.model_name,
            request_sha256=active_request_hash,
            error_code=quota_error_code or error_code,
            error_message=error_message[:500],
            elapsed_seconds=round(time.monotonic() - t0, 3),
        )
        emit(receipt)
        return None, receipt
