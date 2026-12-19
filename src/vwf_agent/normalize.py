"""Deterministic VWF allele normalization, legacy offset mapping, and VWFP1 tagging.

Canonical reference (frozen for pilot):
- Genome build: GRCh38
- MANE Select transcript: NM_000552.5 (Ensembl ENST00000261405.10)
- UniProt: P04275 (prepro-VWF 2813 aa; mature VWF starts at codon 764, offset +763)
- VWFP1 pseudogene homologous region: exons 23–34
"""

from __future__ import annotations

import re
from typing import Iterable

from .schemas import NormalizedAllele, PopulationFrequency

MATURE_PROTEIN_OFFSET = 763
VWFP1_EXON_RANGE = (23, 34)

AA1_TO_AA3: dict[str, str] = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
    "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
    "*": "Ter", "X": "Ter",
}
AA3_TO_AA1: dict[str, str] = {v.lower(): k for k, v in AA1_TO_AA3.items() if k != "X"}

# UniProt P04275 canonical domain hints (reference/hint only — NEVER subtype evidence)
VWF_DOMAIN_BOUNDARIES: list[tuple[int, int, str]] = [
    (1, 763, "Propeptide (D1-D2)"),
    (764, 1270, "D'D3"),
    (1271, 1464, "A1"),
    (1465, 1672, "A2"),
    (1673, 1874, "A3"),
    (1875, 2254, "D4"),
    (2255, 2720, "C1-C6"),
    (2721, 2813, "CK"),
]

_HGVS_C_RE = re.compile(r"c\.([^\s,;()]+)", re.IGNORECASE)
_PROT_3_RE = re.compile(r"(?:p\.)?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*|Ter|fs\S*)")
_PROT_1_RE = re.compile(r"(?:p\.)?([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY\*X]|fs\S*)")
_EXON_NUM_RE = re.compile(r"(?:ex(?:on)?\.?\s*)?(\d+)", re.IGNORECASE)
_PMID_RE = re.compile(r"(?:PMID[:\s]*)?(\d{7,9})", re.IGNORECASE)


def map_protein_domain_hint(aa_pos: int | None) -> str | None:
    """Return UniProt P04275 domain hint for a prepro-VWF amino acid position."""
    if aa_pos is None:
        return None
    for start, end, label in VWF_DOMAIN_BOUNDARIES:
        if start <= aa_pos <= end:
            return label
    return None


def parse_protein_change(raw: str | None) -> tuple[str, int, str] | None:
    """Parse 3-letter or 1-letter protein change into (ref_aa3, pos, alt_aa3_or_suffix)."""
    if not raw:
        return None
    s = raw.strip().replace(" ", "")
    m3 = _PROT_3_RE.search(s)
    if m3:
        return m3.group(1), int(m3.group(2)), m3.group(3)
    m1 = _PROT_1_RE.search(s)
    if m1:
        ref3 = AA1_TO_AA3.get(m1.group(1))
        alt_raw = m1.group(3)
        alt3 = AA1_TO_AA3.get(alt_raw, alt_raw)
        if ref3:
            return ref3, int(m1.group(2)), alt3
    return None


def convert_legacy_mature_protein(
    legacy_protein: str,
    expected_ref_aa: str | None = None,
) -> tuple[str | None, bool, str | None]:
    """Convert confirmed mature-protein numbering (+763) to prepro-VWF p. notation.

    Example: R543W -> p.Arg1306Trp; Pro503Leu -> p.Pro1266Leu.
    Only validates offset when expected_ref_aa matches (if provided).
    """
    parsed = parse_protein_change(legacy_protein)
    if parsed is None:
        return None, False, f"UNPARSEABLE_LEGACY_PROTEIN:{legacy_protein}"
    ref3, pos, alt3 = parsed
    if pos > 2050:
        return None, False, f"POSITION_EXCEEDS_MATURE_VWF_LENGTH:{pos}"
    prepro_pos = pos + MATURE_PROTEIN_OFFSET
    canonical_p = f"p.{ref3}{prepro_pos}{alt3}"
    if expected_ref_aa is not None:
        exp_norm = AA1_TO_AA3.get(expected_ref_aa.strip().upper(), expected_ref_aa.strip())
        if exp_norm.lower() != ref3.lower():
            return (
                canonical_p,
                False,
                f"LEGACY_REF_AA_MISMATCH:expected={exp_norm},got={ref3}",
            )
    return canonical_p, True, None


def normalize_hgvs_c(raw: str | None) -> str | None:
    """Normalize raw cDNA HGVS string to canonical 'c.<expr>' without whitespace."""
    if not raw:
        return None
    cleaned = raw.strip().replace(" ", "")
    if not cleaned or cleaned.upper() in {"NA", "#N/A", "NONE", "-"}:
        return None
    m = _HGVS_C_RE.search(cleaned)
    if m:
        return f"c.{m.group(1)}"
    if re.match(r"^-?\d+", cleaned):
        return f"c.{cleaned}"
    return cleaned


def extract_exon_number(raw_exon: str | int | None) -> int | None:
    if raw_exon is None:
        return None
    if isinstance(raw_exon, int):
        return raw_exon
    m = _EXON_NUM_RE.search(str(raw_exon))
    return int(m.group(1)) if m else None


def extract_pmids(raw_pub: str | None) -> list[str]:
    """Extract deduplicated PMIDs from HGMD Publication column or citation strings."""
    if not raw_pub:
        return []
    s = str(raw_pub).strip()
    if not s or s.upper() in {"NA", "#N/A", "NONE"}:
        return []
    found = _PMID_RE.findall(s)
    return list(dict.fromkeys(found))


def build_allele_key(
    *,
    grch38_chrom: str | None = None,
    grch38_pos: int | None = None,
    grch38_ref: str | None = None,
    grch38_alt: str | None = None,
    canonical_hgvs_c: str | None = None,
    raw_hgvs_c: str | None = None,
) -> str:
    """Construct a strict allele-level canonical key.

    Guarantees two distinct alleles sharing the same rsID (e.g., rs61749370
    c.3797C>T vs c.3797C>A) NEVER collide into the same allele_key.
    """
    if grch38_pos is not None and grch38_ref and grch38_alt:
        chrom = (grch38_chrom or "12").replace("chr", "")
        return f"GRCh38:chr{chrom}:{grch38_pos}:{grch38_ref.upper()}>{grch38_alt.upper()}"
    if canonical_hgvs_c:
        return f"NM_000552.5:{canonical_hgvs_c}"
    if raw_hgvs_c:
        return f"RAW:{raw_hgvs_c.strip().replace(' ', '')}"
    raise ValueError("VWF_CANNOT_BUILD_ALLELE_KEY_WITHOUT_COORDS_OR_HGVS")


def generate_search_aliases(allele: NormalizedAllele) -> list[str]:
    """Generate allele-specific search aliases (rsID + current HGVS + verified legacy)."""
    aliases: list[str] = []
    if allele.rsid:
        aliases.append(allele.rsid)
    if allele.canonical_hgvs_c:
        aliases.append(allele.canonical_hgvs_c)
        aliases.append(f"NM_000552.5:{allele.canonical_hgvs_c}")
    if allele.canonical_hgvs_p:
        aliases.append(allele.canonical_hgvs_p)
        parsed = parse_protein_change(allele.canonical_hgvs_p)
        if parsed:
            ref3, pos, alt3 = parsed
            ref1 = AA3_TO_AA1.get(ref3.lower())
            alt1 = AA3_TO_AA1.get(alt3.lower())
            if ref1 and alt1:
                aliases.append(f"{ref1}{pos}{alt1}")
                aliases.append(f"p.{ref1}{pos}{alt1}")
    if allele.legacy_mature_protein and allele.legacy_offset_verified:
        aliases.append(allele.legacy_mature_protein)
    return list(dict.fromkeys(aliases))


def normalize_allele(
    *,
    raw_hgvs_c: str | None = None,
    raw_hgvs_p: str | None = None,
    legacy_mature_protein: str | None = None,
    expected_ref_aa: str | None = None,
    grch38_chrom: str | None = "12",
    grch38_pos: int | None = None,
    grch38_ref: str | None = None,
    grch38_alt: str | None = None,
    rsid: str | None = None,
    exon: str | int | None = None,
    clinvar_vcv: str | None = None,
    clinvar_classification: str | None = None,
    clinvar_review_status: str | None = None,
    clinvar_conditions: str | None = None,
    hgmd_tag: str | None = None,
    hgmd_disease: str | None = None,
    hgmd_publication_raw: str | None = None,
    population_freq: PopulationFrequency | None = None,
) -> NormalizedAllele:
    """Normalize raw variant attributes into a canonical NormalizedAllele Wire object."""
    warnings: list[str] = []
    manual_review = False

    canon_c = normalize_hgvs_c(raw_hgvs_c)
    canon_p: str | None = None
    aa_pos: int | None = None
    legacy_verified = False

    if raw_hgvs_p:
        parsed = parse_protein_change(raw_hgvs_p)
        if parsed:
            ref3, pos, alt3 = parsed
            canon_p = f"p.{ref3}{pos}{alt3}"
            aa_pos = pos
        else:
            warnings.append(f"UNPARSEABLE_PROTEIN_HGVS:{raw_hgvs_p}")

    if legacy_mature_protein:
        conv_p, ok, err = convert_legacy_mature_protein(
            legacy_mature_protein, expected_ref_aa=expected_ref_aa
        )
        if ok:
            legacy_verified = True
            if canon_p is None and conv_p is not None:
                canon_p = conv_p
                parsed_conv = parse_protein_change(conv_p)
                if parsed_conv:
                    aa_pos = parsed_conv[1]
            elif canon_p is not None and conv_p is not None and canon_p != conv_p:
                warnings.append(f"LEGACY_CANONICAL_MISMATCH:{conv_p}!={canon_p}")
                manual_review = True
        else:
            if err:
                warnings.append(err)
            manual_review = True

    exon_num = extract_exon_number(exon)
    in_vwfp1 = exon_num is not None and (VWFP1_EXON_RANGE[0] <= exon_num <= VWFP1_EXON_RANGE[1])
    domain_hint = map_protein_domain_hint(aa_pos)

    allele_key = build_allele_key(
        grch38_chrom=grch38_chrom,
        grch38_pos=grch38_pos,
        grch38_ref=grch38_ref,
        grch38_alt=grch38_alt,
        canonical_hgvs_c=canon_c,
        raw_hgvs_c=raw_hgvs_c,
    )

    pop = population_freq or PopulationFrequency()
    if pop.af is not None and pop.status == "OBSERVED" and pop.descriptive_af_lt_001 is None:
        pop = pop.model_copy(update={"descriptive_af_lt_001": pop.af < 0.01})

    return NormalizedAllele(
        allele_key=allele_key,
        raw_hgvs_c=raw_hgvs_c,
        raw_hgvs_p=raw_hgvs_p,
        canonical_hgvs_c=canon_c,
        canonical_hgvs_p=canon_p,
        legacy_mature_protein=legacy_mature_protein,
        legacy_offset_verified=legacy_verified,
        grch38_chrom=grch38_chrom,
        grch38_pos=grch38_pos,
        grch38_ref=grch38_ref.upper() if grch38_ref else None,
        grch38_alt=grch38_alt.upper() if grch38_alt else None,
        rsid=rsid.strip() if rsid else None,
        exon=exon_num,
        domain_hint=domain_hint,
        in_vwfp1_homologous_region=in_vwfp1,
        normalization_warnings=warnings,
        requires_manual_mapping_review=manual_review,
        clinvar_vcv=clinvar_vcv,
        clinvar_classification=clinvar_classification,
        clinvar_review_status=clinvar_review_status,
        clinvar_conditions=clinvar_conditions,
        hgmd_tag=hgmd_tag,
        hgmd_disease=hgmd_disease,
        hgmd_publications=extract_pmids(hgmd_publication_raw),
        population_freq=pop,
    )


def deduplicate_literature_pmids(pmids: Iterable[str]) -> list[str]:
    """Deduplicate PMIDs at the literature layer without collapsing per-case records."""
    return list(dict.fromkeys(p.strip() for p in pmids if p and p.strip()))
