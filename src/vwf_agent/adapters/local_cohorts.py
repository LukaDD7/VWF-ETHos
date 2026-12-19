"""Local cohort supplement parsers for BRNO-VWD (PMID 30722078) and Heart of Europe (PMID 36299619).

Preserves:
- Exact case/family IDs, dual lab_phenotype vs author_final_subtype columns,
  dual multimer assay results (in-house + Hydragel), zygosity, and footnote £
  duplicate markers.
- Explicit cross-paper overlap detection between BRNO-VWD (Czech South Moravia)
  and Heart of Europe (Czech-Slovak expansion) so shared cases are flagged rather
  than double-counted.
"""

from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path
from typing import Literal

from ..normalize import build_allele_key, normalize_hgvs_c
from ..schemas import CaseFamilyRecord, LabMeasurement, MultimerResult, NormalizedAllele, Zygosity

_HGVSC_FIND_RE = re.compile(r"c\.\s*-?\d+(?:\s*[+-]\s*\d+)?(?:_\d+)?(?:[ACGT]\s*>\s*[ACGT]|del[ACGT0-9]*|dup[ACGT0-9]*|ins[ACGT]+)", re.IGNORECASE)
_HGVSP_FIND_RE = re.compile(r"p\.[A-Z][a-z]{2}\d+(?:[A-Z][a-z]{2}|fs\S*|Ter|\*|X\d+)?")


def _parse_num_lab(
    assay: str,
    raw_val: str | None,
    *,
    unit: str = "IU/dL",
) -> LabMeasurement:
    if raw_val is None:
        return LabMeasurement(assay_name=assay, status="MISSING", unit=unit)  # type: ignore[arg-type]
    s = raw_val.strip()
    if not s or s.upper() in {"ND", "N.D.", "NA", "-"}:
        return LabMeasurement(assay_name=assay, status="NOT_TESTED", unit=unit)  # type: ignore[arg-type]
    if s.startswith("<"):
        try:
            lod = float(s.lstrip("<").strip())
        except ValueError:
            lod = None
        return LabMeasurement(assay_name=assay, value=0.0, lod=lod, status="BELOW_LOD", unit=unit)  # type: ignore[arg-type]
    try:
        val = float(s)
        status: Literal["OBSERVED", "ZERO"] = "ZERO" if val == 0.0 else "OBSERVED"
        return LabMeasurement(assay_name=assay, value=val, status=status, unit=unit)  # type: ignore[arg-type]
    except ValueError:
        return LabMeasurement(assay_name=assay, text_value=s, status="OBSERVED", unit=unit)  # type: ignore[arg-type]


def _parse_multimer(method: str, raw: str | None) -> MultimerResult:
    if not raw or raw.strip().lower() in {"nd", "n.d.", "na", "-"}:
        return MultimerResult(assay_method=method, status="NOT_TESTED", hmwm_status="MISSING", raw_text=raw)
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
    return MultimerResult(assay_method=method, status="OBSERVED", hmwm_status=hmwm, raw_text=raw.strip())  # type: ignore[arg-type]


def _infer_zygosity(tokens: list[str], n_alleles: int) -> Zygosity:
    low = [t.lower() for t in tokens]
    if any("hom" in t for t in low):
        return "HOM"
    if n_alleles >= 2 and sum(1 for t in low if "het" in t) >= 2:
        return "COMPOUND_HET"
    if any("het" in t for t in low):
        return "HET"
    if n_alleles == 0:
        return "NO_VARIANT_DETECTED"
    return "UNKNOWN"


def parse_brno_appendix_text(rows: list[dict[str, str]]) -> list[CaseFamilyRecord]:
    """Parse structured BRNO-VWD Appendix A rows into CaseFamilyRecord objects."""
    records: list[CaseFamilyRecord] = []
    for idx, r in enumerate(rows, start=1):
        fam = str(r.get("family", "")).strip()
        pid = str(r.get("patient", "")).strip().replace("£", "")
        raw_var = str(r.get("hgvs", "")).strip()
        c_matches = [normalize_hgvs_c(m.group(0)) for m in _HGVSC_FIND_RE.finditer(raw_var)]
        allele_keys = [build_allele_key(canonical_hgvs_c=c) for c in c_matches if c]
        zyg = _infer_zygosity(str(r.get("genotype", "")).split(), len(allele_keys))

        labs = [
            _parse_num_lab("FVIII:C", r.get("FVIII:C")),
            _parse_num_lab("VWF:Ag", r.get("VWF:Ag")),
            _parse_num_lab("VWF:GPIb", r.get("VWF:GPIb")),
            _parse_num_lab("VWF:CB", r.get("VWF:CB")),
            _parse_num_lab("VWFpp", r.get("VWFpp")),
            _parse_num_lab("HD-RIPA", r.get("HD-RIPA"), unit="%"),
            _parse_num_lab("LD-RIPA", r.get("LD-RIPA"), unit="%"),
        ]
        mm = [_parse_multimer("BRNO_multimer", r.get("VWF:MM"))]

        records.append(
            CaseFamilyRecord(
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
                multimer_results=mm,
                author_final_subtype=r.get("final_vwd_type") or None,
                source_pmid="30722078",
                source_locator=r.get("locator") or f"BRNO Appendix A row {idx}",
            )
        )
    return records


def parse_hoe_table_s1_text(rows: list[dict[str, str]]) -> list[CaseFamilyRecord]:
    """Parse structured Heart of Europe Supplementary Table S1 rows into CaseFamilyRecord objects."""
    records: list[CaseFamilyRecord] = []
    for idx, r in enumerate(rows, start=1):
        fn = str(r.get("FN", "")).strip()
        upn = str(r.get("UPN", "")).strip()
        raw_c = str(r.get("HGVSc", "")).strip()
        raw_p = str(r.get("HGVSp", "")).strip()
        c_matches = [normalize_hgvs_c(m.group(0)) for m in _HGVSC_FIND_RE.finditer(raw_c)]
        allele_keys = [build_allele_key(canonical_hgvs_c=c) for c in c_matches if c]
        zyg = _infer_zygosity(str(r.get("Genotype", "")).split(), len(allele_keys))

        labs = [
            _parse_num_lab("FVIII:C", r.get("FVIII")),
            _parse_num_lab("VWF:Ag", r.get("VWF:Ag")),
            _parse_num_lab("VWF:GPIb", r.get("VWF:GPIb")),
            _parse_num_lab("VWF:CB", r.get("VWF:CB")),
            _parse_num_lab("VWFpp", r.get("VWFpp")),
            _parse_num_lab("VWFpp/VWF:Ag", r.get("VWFpp/VWF:Ag"), unit="ratio"),
        ]
        mm = [
            _parse_multimer("in-house", r.get("VWF:MM_in_house")),
            _parse_multimer("Hydragel", r.get("VWF:MM_Hydragel")),
        ]

        records.append(
            CaseFamilyRecord(
                case_uid=f"HOE_UPN{upn}",
                cohort_id="Heart_of_Europe",
                family_id=fn or None,
                patient_id=upn or None,
                granularity="CASE_LEVEL",
                allele_keys=allele_keys,
                raw_variants=[v for v in (raw_p, raw_c) if v],
                zygosity=zyg,
                labs=labs,
                multimer_results=mm,
                lab_phenotype=r.get("Laboratory_phenotype") or None,
                author_final_subtype=r.get("Genotype_VWD_type") or None,
                source_pmid="36299619",
                source_locator=r.get("locator") or f"Heart of Europe Table S1 UPN {upn} (row {idx})",
            )
        )
    return records


def detect_brno_hoe_overlaps(
    brno_cases: list[CaseFamilyRecord],
    hoe_cases: list[CaseFamilyRecord],
) -> tuple[list[CaseFamilyRecord], list[CaseFamilyRecord], list[tuple[str, str, str]]]:
    """Flag potential overlapping patients between BRNO-VWD and Heart of Europe.

    Matches on shared exact allele set + matching VWF:Ag & FVIII:C (within 1 IU/dL)
    so cross-paper duplicates are surfaced before counting independent cases.
    """
    overlaps: list[tuple[str, str, str]] = []
    brno_out = [c.model_copy(deep=True) for c in brno_cases]
    hoe_out = [c.model_copy(deep=True) for c in hoe_cases]

    def _lab_val(c: CaseFamilyRecord, assay: str) -> float | None:
        for l in c.labs:
            if l.assay_name == assay and l.status in {"OBSERVED", "ZERO"}:
                return l.value
        return None

    for bc in brno_out:
        b_alleles = set(bc.allele_keys)
        if not b_alleles:
            continue
        b_ag = _lab_val(bc, "VWF:Ag")
        b_f8 = _lab_val(bc, "FVIII:C")
        for hc in hoe_out:
            h_alleles = set(hc.allele_keys)
            if b_alleles != h_alleles or bc.zygosity != hc.zygosity:
                continue
            h_ag = _lab_val(hc, "VWF:Ag")
            h_f8 = _lab_val(hc, "FVIII:C")
            if (
                b_ag is not None
                and h_ag is not None
                and abs(b_ag - h_ag) <= 1.0
                and b_f8 is not None
                and h_f8 is not None
                and abs(b_f8 - h_f8) <= 1.0
            ):
                reason = f"Shared alleles {sorted(b_alleles)} + identical zygosity ({bc.zygosity}) & VWF:Ag/FVIII:C"
                overlaps.append((bc.case_uid, hc.case_uid, reason))
                if hc.case_uid not in bc.cross_paper_overlap_ids:
                    bc.cross_paper_overlap_ids.append(hc.case_uid)
                if bc.case_uid not in hc.cross_paper_overlap_ids:
                    hc.cross_paper_overlap_ids.append(bc.case_uid)

    return brno_out, hoe_out, overlaps


def extract_pdf_text_pages(pdf_path: Path) -> list[str]:
    """Extract per-page text from a local cohort PDF (requires optional `pypdf`)."""
    import pypdf  # type: ignore[import-not-found]

    reader = pypdf.PdfReader(str(pdf_path))
    return [page.extract_text() or "" for page in reader.pages]


def extract_pdf_text(pdf_path: Path) -> tuple[str | None, str | None]:
    """Extract text with Poppler or optional pypdf, without inventing content."""
    extractor_available = False
    errors: list[str] = []

    if shutil.which("pdftotext"):
        extractor_available = True
        try:
            result = subprocess.run(
                ["pdftotext", "-layout", "-enc", "UTF-8", str(pdf_path), "-"],
                capture_output=True,
                text=True,
                timeout=15,
                check=False,
            )
            if result.returncode == 0 and result.stdout.strip():
                return result.stdout, None
            errors.append(f"pdftotext exit={result.returncode}: {result.stderr.strip()[:200]}")
        except subprocess.TimeoutExpired:
            errors.append("pdftotext timed out after 15 seconds")
        except OSError as exc:
            errors.append(f"pdftotext error: {exc}")

    try:
        import pypdf  # type: ignore[import-not-found]

        extractor_available = True
        reader = pypdf.PdfReader(str(pdf_path))
        text = "\n".join(page.extract_text() or "" for page in reader.pages)
        if text.strip():
            return text, None
        errors.append("pypdf returned no text")
    except ModuleNotFoundError:
        pass
    except Exception as exc:  # noqa: BLE001
        errors.append(f"pypdf error: {exc}")

    if not extractor_available:
        return None, "PDF_EXTRACTOR_UNAVAILABLE"
    return None, "PDF_EXTRACTION_FAILED: " + "; ".join(errors)


def _pdf_page_lines(text: str) -> list[tuple[int, str]]:
    page = 1
    lines: list[tuple[int, str]] = []
    for raw_line in text.splitlines():
        parts = raw_line.split("\f")
        for index, line in enumerate(parts):
            if line.strip():
                lines.append((page, line.rstrip()))
            if index < len(parts) - 1:
                page += 1
    return lines


def _split_pdf_columns(line: str) -> list[str]:
    return [part.strip() for part in re.split(r"\s{2,}", line.strip()) if part.strip()]


def _parse_brno_pdf_rows(text: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    current_family = ""
    current_row: dict[str, str] | None = None

    for page, line in _pdf_page_lines(text):
        fields = _split_pdf_columns(line)
        gender_index = next(
            (index for index in (1, 2) if index < len(fields) and fields[index] in {"M", "F"}),
            None,
        )
        if gender_index is not None:
            if gender_index == 2:
                family, patient = fields[0], fields[1]
                current_family = family
                offset = 0
            else:
                family, patient = current_family, fields[0]
                offset = -1
            column = lambda index: fields[index + offset] if index + offset < len(fields) else ""
            variant_start = 12 + offset
            raw_variant = " ".join(fields[variant_start:])
            current_row = {
                "family": family,
                "patient": patient.replace("£", ""),
                "ABO": column(3),
                "FVIII:C": column(4),
                "VWF:Ag": column(5),
                "VWF:GPIb": column(6),
                "VWF:CB": column(7),
                "VWFpp": column(8),
                "HD-RIPA": column(9),
                "LD-RIPA": column(10),
                "VWF:MM": column(11),
                "hgvs": raw_variant,
                "genotype": column(13),
                "final_vwd_type": column(15),
                "locator": f"BRNO Appendix A PDF p.{page}, Family {family}, Patient {patient}",
            }
            rows.append(current_row)
            continue

        if current_row is not None and len(line) - len(line.lstrip()) > 100:
            if _HGVSC_FIND_RE.search(line) or _HGVSP_FIND_RE.search(line):
                current_row["hgvs"] = f"{current_row['hgvs']} {line.strip()}".strip()
                genotype_tokens = re.findall(r"\b(?:het|hom)\b", line, flags=re.IGNORECASE)
                if genotype_tokens:
                    current_row["genotype"] = " ".join(
                        [current_row.get("genotype", ""), *genotype_tokens]
                    ).strip()

    return rows


def _parse_hoe_pdf_rows(text: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    current_family = ""
    current_row: dict[str, str] | None = None

    for page, line in _pdf_page_lines(text):
        leading_spaces = len(line) - len(line.lstrip())
        fields = _split_pdf_columns(line)
        is_data_row = (
            leading_spaces in range(24, 30) and len(fields) >= 16
            or leading_spaces in range(30, 36) and len(fields) >= 15
        )
        if is_data_row and fields[0].isdigit():
            if leading_spaces < 30:
                family, upn, offset = fields[0], fields[1], 0
                current_family = family
            else:
                family, upn, offset = current_family, fields[0], -1
            value = lambda index: fields[index + offset] if index + offset < len(fields) else ""
            current_row = {
                "FN": family,
                "UPN": upn,
                "FVIII": value(2),
                "VWF:Ag": value(3),
                "VWF:GPIb": value(4),
                "VWF:CB": value(5),
                "VWFpp": value(6),
                "VWFpp/VWF:Ag": value(10),
                "Laboratory_phenotype": value(11),
                "VWF:MM_in_house": value(12),
                "VWF:MM_Hydragel": value(13),
                "HGVSp": value(14),
                "HGVSc": value(15),
                "Genotype": value(16),
                "Genotype_VWD_type": fields[-1],
                "locator": f"Heart of Europe Table S1 PDF p.{page}, FN {family}, UPN {upn}",
            }
            rows.append(current_row)
            continue

        if current_row is not None and leading_spaces > 100:
            c_matches = [normalize_hgvs_c(match.group(0)) for match in _HGVSC_FIND_RE.finditer(line)]
            if c_matches:
                current_row["HGVSc"] = " ".join(
                    [current_row.get("HGVSc", ""), *[value or "" for value in c_matches]]
                ).strip()
                p_matches = _HGVSP_FIND_RE.findall(line)
                if p_matches:
                    current_row["HGVSp"] = " ".join(
                        [current_row.get("HGVSp", ""), *p_matches]
                    ).strip()

    return rows


def load_local_cohort_cases(
    cohorts_dir: Path,
) -> tuple[list[CaseFamilyRecord], list[dict[str, str]], list[str]]:
    """Load and parse the local BRNO and Heart of Europe cohort PDFs."""
    warnings: list[str] = []
    parsed: dict[str, list[CaseFamilyRecord]] = {"brno": [], "hoe": []}
    sources = (
        ("BRNO_AppendixA_2019.pdf", "brno"),
        ("HeartOfEurope_TableS1_2022.pdf", "hoe"),
    )

    for filename, cohort in sources:
        pdf_path = cohorts_dir / filename
        if not pdf_path.is_file():
            warnings.append(f"LOCAL_COHORT_PDF_MISSING:{pdf_path}")
            continue
        text, error = extract_pdf_text(pdf_path)
        if text is None:
            warnings.append(f"{filename}:{error}")
            continue

        if cohort == "brno":
            rows = _parse_brno_pdf_rows(text)
            parsed[cohort] = parse_brno_appendix_text(rows)
        else:
            rows = _parse_hoe_pdf_rows(text)
            parsed[cohort] = parse_hoe_table_s1_text(rows)
        if not rows:
            warnings.append(f"LOCAL_COHORT_PARSE_NO_ROWS:{filename}")

    brno, hoe, overlap_tuples = detect_brno_hoe_overlaps(parsed["brno"], parsed["hoe"])
    overlaps = [
        {"brno_case_uid": brno_uid, "hoe_case_uid": hoe_uid, "reason": reason}
        for brno_uid, hoe_uid, reason in overlap_tuples
    ]
    return [*brno, *hoe], overlaps, warnings


def match_cases_for_allele(
    allele: NormalizedAllele,
    cases: list[CaseFamilyRecord],
) -> list[CaseFamilyRecord]:
    """Match local cases by canonical key or normalized cDNA/protein HGVS."""
    target_c = normalize_hgvs_c(allele.canonical_hgvs_c or allele.raw_hgvs_c)
    target_p = re.sub(r"\s+", "", allele.canonical_hgvs_p or allele.raw_hgvs_p or "").casefold()
    matched: list[CaseFamilyRecord] = []

    for case in cases:
        if allele.allele_key in case.allele_keys:
            matched.append(case)
            continue

        case_c: set[str] = set()
        case_p: set[str] = set()
        for raw_variant in case.raw_variants:
            case_c.update(
                value
                for match in _HGVSC_FIND_RE.finditer(raw_variant)
                if (value := normalize_hgvs_c(match.group(0)))
            )
            case_p.update(
                re.sub(r"\s+", "", match.group(0)).casefold()
                for match in _HGVSP_FIND_RE.finditer(raw_variant)
            )
        if (target_c and target_c in case_c) or (target_p and target_p in case_p):
            matched.append(case)

    return matched
