"""Traceable local BRNO-VWD and Heart of Europe cohort supplement parsers."""

from __future__ import annotations

from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
import re
import shutil
import subprocess
from typing import Literal

from ..normalize import build_allele_key, normalize_hgvs_c
from ..schemas import CaseFamilyRecord, LabMeasurement, MultimerResult, NormalizedAllele, Zygosity

_BRNO_PDF = "BRNO_AppendixA_2019.pdf"
_HOE_PDF = "HeartOfEurope_TableS1_2022.pdf"
_BRNO_COLUMNS = (
    "family", "patient", "gender", "ABO", "FVIII:C", "VWF:Ag", "VWF:GPIb",
    "VWF:CB", "VWFpp", "HD-RIPA", "LD-RIPA", "VWF:MM", "hgvs", "genotype",
    "exon_domain", "final_vwd_type",
)
_HOE_COLUMNS = (
    "FN", "UPN", "FVIII", "VWF:Ag", "VWF:GPIb", "VWF:CB", "VWFpp",
    "FVIII:C/VWF:Ag", "VWF:GPIb/VWF:Ag", "VWF:CB/VWF:Ag", "VWFpp/VWF:Ag",
    "Laboratory_phenotype", "VWF:MM_in_house", "VWF:MM_Hydragel",
    "HGVSp", "HGVSc", "Genotype", "MLPA_large_deletion", "MLPA_Genotype",
    "Genotype_VWD_type",
)
_CELL_RE = re.compile(r"\S+(?: \S+)*")
_C_POSITION = r"(?:-?\d+|\*\d+)(?:\s*[+-]\s*\d+)?"
_HGVSC_FIND_RE = re.compile(
    rf"\bc\.\s*{_C_POSITION}(?:\s*_\s*{_C_POSITION})?\s*"
    r"(?:[ACGT]\s*>\s*[ACGT]|delins[ACGT]+|del(?:[ACGT]+|\d+)?|"
    r"dup(?:[ACGT]+|\d+)?|ins[ACGT]+)(?![A-Za-z0-9_>])",
    re.IGNORECASE,
)
_HGVSP_FIND_RE = re.compile(
    r"\bp\.\s*[A-Z][a-z]{2}\d+(?:[A-Z][a-z]{2}|fs\S*|Ter|\*|X\d+)",
    re.IGNORECASE,
)
_MISSING_TEXT = {"ND", "N.D.", "NA", "N/A", "-"}
_BRNO_HEADER_FRAGMENTS = {
    "(P)", "GPIb", "CB", "RIPA", "MM", "type", "/domain", "domain",
    "/do-", "main", "VWD", "classifi-", "cation",
}
_HOE_HEADER_FRAGMENTS = {
    "Ag", "GPIb", "CB", "VWF:Ag", "GPIb/", "phenotype", "in-house",
    "Hydragel", "deletion", "type",
}


@dataclass
class LocalCohortDataset:
    """Parsed source patients, with PDF row counts and suspected shared patients."""

    cases: list[CaseFamilyRecord]
    overlaps: list[dict[str, str]]
    parsing_warnings: list[str]
    pdf_stats: dict[str, dict]


def _coding_text(raw: str) -> str:
    # These PDF fonts emit thorn for plus and typographic dashes for hyphens.
    literal = raw.replace("þ", "+").replace("–", "-").replace("−", "-")

    def normalize_range(match: re.Match[str]) -> str:
        start, end, deleted = match.groups()
        # Legacy inclusive deletion ranges are unambiguous when their sequence
        # length agrees with both endpoints.
        if int(end) - int(start) + 1 == len(deleted):
            return f"c.{start}_{end}del{deleted}"
        return match.group(0)

    return re.sub(
        r"c\.\s*(\d+)\s*-\s*(\d+)\s*del([ACGT]+)\b",
        normalize_range, literal, flags=re.IGNORECASE,
    )


def _coding_changes(raw: str) -> list[str]:
    return list(dict.fromkeys(
        value
        for m in _HGVSC_FIND_RE.finditer(_coding_text(raw))
        if (value := normalize_hgvs_c(m.group(0)))
    ))


def _parse_num_lab(
    assay: str,
    raw_val: str | None,
    *,
    unit: str = "IU/dL",
) -> LabMeasurement:
    if assay == "FVIII:C/VWF:Ag" or assay == "VWF:GPIb/VWF:Ag":
        fields = {"assay_name": "OTHER", "assay_name_raw": assay}
    else:
        fields = {"assay_name": assay}
    if raw_val is None or not raw_val.strip():
        return LabMeasurement(**fields, status="MISSING", unit=unit)
    s = raw_val.strip()
    if s.upper() in _MISSING_TEXT:
        return LabMeasurement(**fields, status="NOT_TESTED", unit=unit, text_value=s)
    if s.startswith("<"):
        try:
            lod = float(s[1:].strip())
        except ValueError:
            lod = None
        return LabMeasurement(
            **fields, value=0.0 if lod is not None else None, lod=lod,
            status="BELOW_LOD", unit=unit, text_value=s,
        )
    try:
        val = float(s)
        status: Literal["OBSERVED", "ZERO"] = "ZERO" if val == 0.0 else "OBSERVED"
        return LabMeasurement(**fields, value=val, status=status, unit=unit)
    except ValueError:
        return LabMeasurement(**fields, text_value=s, status="OBSERVED", unit=unit)


def _parse_multimer(method: str, raw: str | None) -> MultimerResult:
    if not raw or not raw.strip():
        return MultimerResult(assay_method=method, status="MISSING", raw_text=raw)
    if raw.strip().upper() in _MISSING_TEXT:
        return MultimerResult(assay_method=method, status="NOT_TESTED", raw_text=raw)
    low = raw.lower()
    if "absent" in low and "ahmwm" not in low:
        hmwm = "ABSENT_ALL"
    elif any(k in low for k in ("ahmwm", "lhmwm", "↓", "reduced", "decreased", "loss")):
        hmwm = "REDUCED_OR_ABSENT"
    elif "sub-band" in low or "triplet" in low:
        hmwm = "ABNORMAL_SUBBAND"
    elif "normal" in low or "nhmwm" in low:
        hmwm = "NORMAL"
    else:
        hmwm = "MISSING"
    return MultimerResult(assay_method=method, hmwm_status=hmwm, raw_text=raw.strip())


def _infer_zygosity(
    tokens: list[str], n_alleles: int, *, no_variant_detected: bool = False,
) -> Zygosity:
    low = [t.lower() for t in tokens]
    if "hom" in low:
        return "UNKNOWN" if "het" in low else "HOM"
    if n_alleles >= 2 and low.count("het") >= 2:
        # The reported heterozygous genotypes do not establish phase.
        return "COMPOUND_HET"
    if "het" in low:
        return "HET"
    if no_variant_detected:
        return "NO_VARIANT_DETECTED"
    return "UNKNOWN"


def _source_row_fields(row: dict[str, str], locator: str) -> dict:
    return {
        "source_locator": locator,
        "source_rows": [{**row, "locator": locator}],
        "source_footnotes": [mark for mark in ("£", "§") if any(mark in v for v in row.values())],
    }


def parse_brno_appendix_text(rows: list[dict[str, str]]) -> list[CaseFamilyRecord]:
    """Parse structured BRNO-VWD Appendix A rows, retaining the source cells."""
    records = []
    for idx, r in enumerate(rows, start=1):
        fam = r.get("family", "").strip()
        pid = r.get("patient", "").replace("£", "").strip()
        raw_var = r.get("hgvs", "").strip()
        changes = _coding_changes(raw_var)
        allele_keys = [build_allele_key(canonical_hgvs_c=c) for c in changes]
        zyg = _infer_zygosity(
            r.get("genotype", "").split(),
            len(allele_keys) + int("deletion" in raw_var.lower()),
            no_variant_detected="no causative" in raw_var.lower(),
        )
        labs = [
            _parse_num_lab(assay, r.get(assay), unit="%" if assay.endswith("RIPA") else "IU/dL")
            for assay in ("FVIII:C", "VWF:Ag", "VWF:GPIb", "VWF:CB", "VWFpp", "HD-RIPA", "LD-RIPA")
        ]
        locator = r.get("locator") or f"BRNO Appendix A row {idx}"
        records.append(CaseFamilyRecord(
            case_uid=f"BRNO_F{fam}_P{pid}",
            cohort_id="BRNO-VWD",
            family_id=fam or None,
            patient_id=pid or None,
            granularity="CASE_LEVEL",
            allele_keys=allele_keys,
            raw_variants=[raw_var] if raw_var else [],
            zygosity=zyg,
            abo_group=r.get("ABO") or None,
            labs=labs,
            multimer_results=[_parse_multimer("BRNO_multimer", r.get("VWF:MM"))],
            author_final_subtype=r.get("final_vwd_type") or None,
            source_pmid="30722078",
            **_source_row_fields(r, locator),
        ))
    return records


def parse_hoe_table_s1_text(rows: list[dict[str, str]]) -> list[CaseFamilyRecord]:
    """Parse Heart of Europe Table S1 with its two phenotype and genotype columns."""
    records = []
    for idx, r in enumerate(rows, start=1):
        fn = r.get("FN", "").strip()
        upn = r.get("UPN", "").strip()
        raw_c = r.get("HGVSc", "").strip()
        raw_p = r.get("HGVSp", "").strip()
        mlpa = r.get("MLPA_large_deletion", "").strip()
        deletion = bool(mlpa and mlpa.casefold() != "normal")
        allele_keys = [build_allele_key(canonical_hgvs_c=c) for c in _coding_changes(raw_c)]
        zyg = _infer_zygosity(
            r.get("Genotype", "").split() + r.get("MLPA_Genotype", "").split(),
            len(allele_keys) + int(deletion),
            no_variant_detected="no causative" in raw_p.lower() and not deletion,
        )
        labs = [_parse_num_lab("FVIII:C", r.get("FVIII"))]
        labs.extend(
            _parse_num_lab(assay, r.get(assay))
            for assay in ("VWF:Ag", "VWF:GPIb", "VWF:CB", "VWFpp")
        )
        labs.extend(
            _parse_num_lab(assay, r.get(assay), unit="ratio")
            for assay in ("FVIII:C/VWF:Ag", "VWF:GPIb/VWF:Ag", "VWF:CB/VWF:Ag", "VWFpp/VWF:Ag")
        )
        locator = r.get("locator") or f"Heart of Europe Table S1 UPN {upn} (row {idx})"
        raw_variants = [v for v in (raw_p, raw_c) if v]
        if deletion:
            raw_variants.append(f"MLPA large deletion: {mlpa}")
        records.append(CaseFamilyRecord(
            case_uid=f"HOE_UPN{upn}",
            cohort_id="Heart_of_Europe",
            family_id=fn or None,
            patient_id=upn or None,
            granularity="CASE_LEVEL",
            allele_keys=allele_keys,
            raw_variants=raw_variants,
            zygosity=zyg,
            labs=labs,
            multimer_results=[
                _parse_multimer("in-house", r.get("VWF:MM_in_house")),
                _parse_multimer("Hydragel", r.get("VWF:MM_Hydragel")),
            ],
            lab_phenotype=r.get("Laboratory_phenotype") or None,
            author_final_subtype=r.get("Genotype_VWD_type") or None,
            source_pmid="36299619",
            **_source_row_fields(r, locator),
        ))
    return records


def detect_brno_hoe_overlaps(
    brno_cases: list[CaseFamilyRecord],
    hoe_cases: list[CaseFamilyRecord],
) -> tuple[list[CaseFamilyRecord], list[CaseFamilyRecord], list[tuple[str, str, str]]]:
    """Flag suspected shared patients using parsed allele sets, zygosity and labs.

    Agreement of published VWF:Ag and FVIII:C within 1 IU/dL is a screening
    criterion for overlap. It cannot establish that patient identities agree.
    """
    overlaps: list[tuple[str, str, str]] = []
    brno_out = [c.model_copy(deep=True) for c in brno_cases]
    hoe_out = [c.model_copy(deep=True) for c in hoe_cases]

    def _lab_val(c: CaseFamilyRecord, assay: str) -> float | None:
        for lab in c.labs:
            if lab.assay_name == assay and lab.status in {"OBSERVED", "ZERO"}:
                return lab.value
        return None

    for bc in brno_out:
        b_alleles = set(bc.allele_keys)
        if not b_alleles or bc.zygosity == "UNKNOWN":
            continue
        b_ag = _lab_val(bc, "VWF:Ag")
        b_f8 = _lab_val(bc, "FVIII:C")
        if b_ag is None or b_f8 is None:
            continue
        for hc in hoe_out:
            if b_alleles != set(hc.allele_keys) or bc.zygosity != hc.zygosity:
                continue
            h_ag = _lab_val(hc, "VWF:Ag")
            h_f8 = _lab_val(hc, "FVIII:C")
            if (
                h_ag is not None and abs(b_ag - h_ag) <= 1.0
                and h_f8 is not None and abs(b_f8 - h_f8) <= 1.0
            ):
                reason = (
                    f"Suspected overlap: shared parsed alleles {sorted(b_alleles)}; "
                    f"zygosity {bc.zygosity}; VWF:Ag {b_ag}/{h_ag} and "
                    f"FVIII:C {b_f8}/{h_f8} IU/dL (within 1 IU/dL)"
                )
                overlaps.append((bc.case_uid, hc.case_uid, reason))
                if hc.case_uid not in bc.cross_paper_overlap_ids:
                    bc.cross_paper_overlap_ids.append(hc.case_uid)
                if bc.case_uid not in hc.cross_paper_overlap_ids:
                    hc.cross_paper_overlap_ids.append(bc.case_uid)
    return brno_out, hoe_out, overlaps


def group_overlapping_cases(cases: list[CaseFamilyRecord]) -> list[list[CaseFamilyRecord]]:
    """Group connected suspected overlaps for conservative independent-case counts."""
    by_id = {case.case_uid: case for case in cases}
    if len(by_id) != len(cases):
        raise ValueError("Deduplicate same-paper case IDs before grouping overlaps")
    neighbors: dict[str, set[str]] = defaultdict(set)
    for case in cases:
        for overlap_id in case.cross_paper_overlap_ids:
            if overlap_id in by_id:
                neighbors[case.case_uid].add(overlap_id)
                neighbors[overlap_id].add(case.case_uid)
    seen: set[str] = set()
    groups = []
    for uid in by_id:
        if uid in seen:
            continue
        pending = [uid]
        members = []
        seen.add(uid)
        while pending:
            current = pending.pop()
            members.append(current)
            for other in sorted(neighbors[current] - seen):
                seen.add(other)
                pending.append(other)
        groups.append([by_id[member] for member in sorted(members)])
    return groups


def extract_pdf_text_pages(pdf_path: Path) -> list[str]:
    """Extract per-page layout text using the optional Python PDF library."""
    import pypdf

    reader = pypdf.PdfReader(str(pdf_path))
    return [page.extract_text(extraction_mode="layout") or "" for page in reader.pages]


def extract_pdf_text(pdf_path: Path) -> tuple[str | None, str | None]:
    """Extract local layout text without discarding page breaks."""
    errors = []
    if shutil.which("pdftotext"):
        try:
            result = subprocess.run(
                ["pdftotext", "-layout", "-enc", "UTF-8", str(pdf_path), "-"],
                capture_output=True, text=True, timeout=15, check=False,
            )
            if result.returncode == 0 and result.stdout.strip():
                return result.stdout, None
            errors.append(f"pdftotext exit={result.returncode}: {result.stderr.strip()[:200]}")
        except (subprocess.TimeoutExpired, OSError) as exc:
            errors.append(f"pdftotext error: {exc}")

    try:
        pages = extract_pdf_text_pages(pdf_path)
        if any(page.strip() for page in pages):
            return "\f".join(pages) + "\f", None
        errors.append("pypdf returned no text")
    except ModuleNotFoundError:
        pass
    except Exception as exc:
        errors.append(f"pypdf error: {exc}")

    if not errors:
        return None, "PDF_EXTRACTOR_UNAVAILABLE"
    return None, "PDF_EXTRACTION_FAILED: " + "; ".join(errors)


def _pdf_pages(text: str) -> list[str]:
    pages = text.split("\f")
    if not pages[-1].strip():
        pages.pop()
    return pages


def _is_page_decoration(line: str) -> bool:
    stripped = line.strip()
    return (
        not stripped
        or stripped in {"Thrombosis and Haemostasis", "TH Open", "Vangenechten et al."}
        or stripped.startswith(("Vol. ", "No. ", "(Continued)", "Results from the ", "© "))
    )


def _parse_pdf_rows(
    text: str, *, brno: bool, warnings: list[str],
) -> list[dict[str, str]]:
    """Read fixed-position cells from each page header, including wrapped rows."""
    columns = _BRNO_COLUMNS if brno else _HOE_COLUMNS
    filename = _BRNO_PDF if brno else _HOE_PDF
    rows: list[dict[str, str]] = []
    family = ""
    section = ""
    current_row: dict[str, str] | None = None

    for page, page_text in enumerate(_pdf_pages(text), 1):
        lines = [line.rstrip() for line in page_text.splitlines()]
        header = None
        for i, line in enumerate(lines):
            if brno and "Patients with type " in line:
                new_section = line.strip()
                if new_section != section:
                    family, current_row = "", None
                    section = new_section
            if (brno and all(word in line for word in ("Family", "Patient", "gender"))) or (
                not brno and all(word in line for word in (" FN ", "UPN", "HGVSc", "Laboratory"))
            ):
                header = i
                break
        if header is None:
            warnings.append(f"{filename}:p.{page}:TABLE_HEADER_MISSING:{page_text.strip()}")
            current_row = None
            continue

        starts = [m.start() for m in _CELL_RE.finditer(lines[header])]
        if len(starts) != len(columns):
            warnings.append(f"{filename}:p.{page}:UNEXPECTED_COLUMN_COUNT:{lines[header]}")
            current_row = None
            continue

        header_fragments = _BRNO_HEADER_FRAGMENTS if brno else _HOE_HEADER_FRAGMENTS
        page_rows = 0
        for line in lines[header + 1:]:
            if line.strip().startswith(("Abbreviations:", "In bold,", "Note:")):
                break
            if _is_page_decoration(line):
                continue
            leading_space = len(line) - len(line.lstrip())
            if line.strip().isdigit() and (leading_space < starts[0] or leading_space > starts[-1] + 2):
                continue
            if set(_CELL_RE.findall(line)) <= header_fragments:
                continue
            cells = [""] * len(columns)
            for match in _CELL_RE.finditer(line):
                index = bisect_right(starts, match.start()) - 1
                if index < 0 or match.start() - starts[index] > 2:
                    warnings.append(f"{filename}:p.{page}:UNLOCATED_CELL:{line.strip()}")
                    continue
                cells[index] = " ".join(filter(None, (cells[index], match.group())))
            patient = cells[1]
            row_start = bool(re.fullmatch(r"\d+\s*£?", patient))
            if row_start:
                if cells[0].isdigit():
                    family = cells[0]
                elif cells[0]:
                    warnings.append(f"{filename}:p.{page}:INVALID_FAMILY_ID:{line.strip()}")
                    family = ""
                if not family:
                    warnings.append(f"{filename}:p.{page}:FAMILY_ID_MISSING:{line.strip()}")
                if brno and cells[2] not in {"M", "F"}:
                    warnings.append(f"{filename}:p.{page}:UNEXPECTED_GENDER:{line.strip()}")
                cells[0] = family
                current_row = dict(zip(columns, cells))
                current_row.update(
                    source_page=str(page), source_end_page=str(page), raw_text=line,
                )
                rows.append(current_row)
                page_rows += 1
            elif current_row is not None and any(cells) and not any(cells[:11]):
                # A row can continue onto the next page, even in its genotype,
                # multimer, or final subtype columns.
                for key, cell in zip(columns, cells):
                    if cell:
                        current_row[key] = " ".join(filter(None, (current_row[key], cell)))
                current_row["source_end_page"] = str(page)
                current_row["raw_text"] += "\n" + line
            else:
                warnings.append(f"{filename}:p.{page}:UNPARSED_TABLE_LINE:{line.strip()}")
                current_row = None
        if page_rows == 0:
            warnings.append(f"{filename}:p.{page}:NO_PATIENT_ROW_STARTS")

    for row in rows:
        pages = f"p.{row['source_page']}"
        if row["source_end_page"] != row["source_page"]:
            pages += f"-{row['source_end_page']}"
        if brno:
            row["locator"] = (
                f"BRNO Appendix A PDF {pages}, Family {row['family']}, Patient {row['patient']}"
            )
        else:
            row["locator"] = (
                f"Heart of Europe Table S1 PDF {pages}, FN {row['FN']}, UPN {row['UPN']}"
            )
    return rows


def _parse_brno_pdf_rows(text: str, warnings: list[str] | None = None) -> list[dict[str, str]]:
    return _parse_pdf_rows(text, brno=True, warnings=warnings if warnings is not None else [])


def _parse_hoe_pdf_rows(text: str, warnings: list[str] | None = None) -> list[dict[str, str]]:
    return _parse_pdf_rows(text, brno=False, warnings=warnings if warnings is not None else [])


def _check_source_record(case: CaseFamilyRecord, warnings: list[str]) -> None:
    raw = " ".join(case.raw_variants)
    coding = _coding_text(raw)
    if len(list(_HGVSC_FIND_RE.finditer(coding))) < len(re.findall(r"\bc\.", coding, re.IGNORECASE)):
        warnings.append(f"{case.source_locator}:UNPARSED_HGVSC:{raw}")
    for lab in case.labs:
        if lab.status == "OBSERVED" and lab.value is None:
            warnings.append(f"{case.source_locator}:UNPARSED_NUMERIC_VALUE:{lab.assay_name}:{lab.text_value}")
    if not case.author_final_subtype:
        warnings.append(f"{case.source_locator}:FINAL_SUBTYPE_MISSING")
    if case.cohort_id == "Heart_of_Europe" and not case.lab_phenotype:
        warnings.append(f"{case.source_locator}:LAB_PHENOTYPE_MISSING")
    # Flag an explicit single SNV/protein position discrepancy without correcting
    # the published allele. Do not attempt to pair multi-allele annotations.
    changes = _coding_changes(raw)
    proteins = re.findall(r"\bp\.\s*[a-z]{3}(\d+)[a-z]{3}\b", raw, re.IGNORECASE)
    if len(changes) == len(proteins) == 1:
        snv = re.fullmatch(r"c\.(\d+)[ACGT]>[ACGT]", changes[0], re.IGNORECASE)
        if snv and (int(snv.group(1)) + 2) // 3 != int(proteins[0]):
            warnings.append(f"{case.source_locator}:SOURCE_HGVS_POSITION_CONFLICT:{raw}")


def _deduplicate_source_patients(
    records: list[CaseFamilyRecord], warnings: list[str],
) -> list[CaseFamilyRecord]:
    """Count a repeated source patient once and retain each physical row."""
    unique: dict[str, CaseFamilyRecord] = {}
    for case in records:
        existing = unique.get(case.case_uid)
        if existing is None:
            unique[case.case_uid] = case.model_copy(deep=True)
            continue
        if "£" not in [*existing.source_footnotes, *case.source_footnotes]:
            warnings.append(f"{case.source_locator}:UNMARKED_DUPLICATE_PATIENT:{case.case_uid}")
        if any(getattr(existing, name) != getattr(case, name) for name in (
            "allele_keys", "zygosity", "labs", "multimer_results",
            "lab_phenotype", "author_final_subtype",
        )):
            warnings.append(f"{case.source_locator}:DUPLICATE_PATIENT_SOURCE_DISAGREEMENT:{case.case_uid}")
        existing.merged_duplicate_locators.append(case.source_locator)
        existing.source_rows.extend(case.source_rows)
        existing.source_footnotes = sorted(set(existing.source_footnotes + case.source_footnotes))
    return list(unique.values())


def load_local_cohort_dataset(cohorts_dir: Path) -> LocalCohortDataset:
    """Parse both PDFs locally and screen for potential cross-paper overlap."""
    warnings: list[str] = []
    parsed: dict[str, list[CaseFamilyRecord]] = {}
    stats: dict[str, dict] = {}
    for filename, parser, converter in (
        (_BRNO_PDF, _parse_brno_pdf_rows, parse_brno_appendix_text),
        (_HOE_PDF, _parse_hoe_pdf_rows, parse_hoe_table_s1_text),
    ):
        parsed[filename] = []
        pdf_path = cohorts_dir / filename
        if not pdf_path.is_file():
            warnings.append(f"LOCAL_COHORT_PDF_MISSING:{pdf_path}")
            continue
        text, error = extract_pdf_text(pdf_path)
        if text is None:
            warnings.append(f"{filename}:{error}")
            continue
        rows = parser(text, warnings)
        records = converter(rows)
        for record in records:
            _check_source_record(record, warnings)
        cases = _deduplicate_source_patients(records, warnings)
        parsed[filename] = cases
        if not rows:
            warnings.append(f"LOCAL_COHORT_PARSE_NO_ROWS:{filename}")
        stats[filename] = {
            "page_count": len(_pdf_pages(text)),
            "physical_row_count": len(rows),
            "row_starts_by_page": dict(sorted(
                Counter(row["source_page"] for row in rows).items(), key=lambda pair: int(pair[0]),
            )),
            "unique_patient_count": len(cases),
            "unique_family_count": len({case.family_id for case in cases if case.family_id}),
            "duplicate_row_count": len(rows) - len(cases),
            "duplicate_patient_ids": [case.case_uid for case in cases if case.merged_duplicate_locators],
            "footnote_duplicate_patient_ids": [case.case_uid for case in cases if "£" in case.source_footnotes],
            "zygosity_counts": dict(Counter(case.zygosity for case in cases)),
            "lab_phenotype_available_count": sum(case.lab_phenotype is not None for case in cases),
            "author_final_subtype_available_count": sum(case.author_final_subtype is not None for case in cases),
            "multimer_methods": sorted({mm.assay_method for case in cases for mm in case.multimer_results}),
            "cases_with_two_observed_multimers": sum(
                sum(mm.status == "OBSERVED" for mm in case.multimer_results) == 2 for case in cases
            ),
        }
    brno, hoe, overlap_tuples = detect_brno_hoe_overlaps(parsed[_BRNO_PDF], parsed[_HOE_PDF])
    overlaps = [
        {"brno_case_uid": b, "hoe_case_uid": h, "reason": reason}
        for b, h, reason in overlap_tuples
    ]
    return LocalCohortDataset([*brno, *hoe], overlaps, warnings, stats)


def load_local_cohort_cases(
    cohorts_dir: Path,
) -> tuple[list[CaseFamilyRecord], list[dict[str, str]], list[str]]:
    """Backward-compatible case loader, with repeat rows merged within a paper."""
    dataset = load_local_cohort_dataset(cohorts_dir)
    return dataset.cases, dataset.overlaps, dataset.parsing_warnings


def match_cases_for_allele(
    allele: NormalizedAllele,
    cases: list[CaseFamilyRecord],
) -> list[CaseFamilyRecord]:
    """Use exact coding matches and allow protein-only clues if coding is absent."""
    target_c = normalize_hgvs_c(allele.canonical_hgvs_c or allele.raw_hgvs_c)
    target_p = re.sub(r"\s+", "", allele.canonical_hgvs_p or allele.raw_hgvs_p or "").casefold()
    matched = []
    for case in cases:
        if allele.allele_key in case.allele_keys:
            matched.append(case)
            continue
        raw = " ".join(case.raw_variants)
        case_c = set(_coding_changes(raw))
        case_p = {
            re.sub(r"\s+", "", match.group(0)).casefold()
            for match in _HGVSP_FIND_RE.finditer(raw)
        }
        if target_c and target_c in case_c:
            matched.append(case)
        elif target_p and target_p in case_p and (not target_c or not re.search(r"\bc\.", raw, re.I)):
            matched.append(case)
    return matched
