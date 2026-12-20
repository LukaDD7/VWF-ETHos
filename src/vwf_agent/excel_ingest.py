"""Zero-dependency-fallback Excel reader for Clinvar_HGMD_merge workbooks.

Uses `openpyxl` when available; otherwise transparently falls back to a pure
Python stdlib `zipfile + xml.etree.ElementTree` .xlsx reader so the pipeline
and test suite run out-of-the-box in minimal environments.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any

from .normalize import extract_exon_number, normalize_allele
from .schemas import NormalizedAllele, PopulationFrequency

_CELL_COL_RE = re.compile(r"^([A-Z]+)")


def _col_letters_to_idx(letters: str) -> int:
    idx = 0
    for ch in letters:
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def _read_xlsx_sheet_stdlib(
    path: Path, sheet_name: str, *, reject_formulas: bool = False,
) -> list[list[Any]]:
    """Minimal stdlib .xlsx worksheet reader (sharedStrings + inlineStr + numeric)."""
    ns_main = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    ns_rel = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"

    with zipfile.ZipFile(path) as zf:
        # 1. Shared strings
        shared_strings: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root_ss = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root_ss.findall(f"{{{ns_main}}}si"):
                texts = [t.text or "" for t in si.iter(f"{{{ns_main}}}t")]
                shared_strings.append("".join(texts))

        # 2. Locate sheet XML path via workbook.xml + workbook.xml.rels
        wb_root = ET.fromstring(zf.read("xl/workbook.xml"))
        rels_root = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rel_map: dict[str, str] = {}
        for rel in rels_root:
            rid = rel.attrib.get("Id")
            target = rel.attrib.get("Target")
            if rid and target:
                rel_map[rid] = target

        sheet_target: str | None = None
        for sh in wb_root.findall(f".//{{{ns_main}}}sheet"):
            if sh.attrib.get("name") == sheet_name:
                rid = sh.attrib.get(f"{{{ns_rel}}}id")
                if rid and rid in rel_map:
                    sheet_target = rel_map[rid]
                break

        if sheet_target is None:
            raise ValueError(f"Sheet {sheet_name!r} not found in {path}")

        # Some writers (including openpyxl) emit absolute package targets.
        sheet_target = sheet_target.lstrip("/")
        sheet_xml_path = sheet_target if sheet_target.startswith("xl/") else f"xl/{sheet_target}"
        rows_out: list[list[Any]] = []
        with zf.open(sheet_xml_path) as f:
            for event, elem in ET.iterparse(f, events=("end",)):
                if elem.tag == f"{{{ns_main}}}row":
                    row_dict: dict[int, Any] = {}
                    max_col = -1
                    for c in elem.findall(f"{{{ns_main}}}c"):
                        ref = c.attrib.get("r", "")
                        if reject_formulas and c.find(f"{{{ns_main}}}f") is not None:
                            raise ValueError(f"Expected a literal cell value at {sheet_name}!{ref}")
                        m = _CELL_COL_RE.match(ref)
                        col_idx = _col_letters_to_idx(m.group(1)) if m else (max_col + 1)
                        ctype = c.attrib.get("t", "")
                        val: Any = None
                        if ctype == "s":
                            v_el = c.find(f"{{{ns_main}}}v")
                            if v_el is not None and v_el.text is not None:
                                s_idx = int(v_el.text)
                                val = shared_strings[s_idx] if s_idx < len(shared_strings) else ""
                        elif ctype == "inlineStr":
                            texts = [t.text or "" for t in c.iter(f"{{{ns_main}}}t")]
                            val = "".join(texts)
                        else:
                            v_el = c.find(f"{{{ns_main}}}v")
                            if v_el is not None:
                                val = v_el.text
                        row_dict[col_idx] = val
                        if col_idx > max_col:
                            max_col = col_idx
                    if max_col >= 0:
                        rows_out.append([row_dict.get(i) for i in range(max_col + 1)])
                    elem.clear()
        return rows_out


def read_xlsx_sheet(
    path: Path, sheet_name: str, *, reject_formulas: bool = False,
) -> list[list[Any]]:
    """Read .xlsx rows, or require literal cells for a signed input sheet."""
    if reject_formulas:
        return _read_xlsx_sheet_stdlib(path, sheet_name, reject_formulas=True)
    try:
        import openpyxl  # type: ignore[import-not-found]

        wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
        ws = wb[sheet_name]
        rows = [list(r) for r in ws.iter_rows(values_only=True)]
        wb.close()
        return rows
    except ModuleNotFoundError:
        return _read_xlsx_sheet_stdlib(path, sheet_name)


def _clean_str(val: Any) -> str | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.upper() in {"NA", "#N/A", "NONE", "-", "."}:
        return None
    return s


def _clean_int(val: Any) -> int | None:
    s = _clean_str(val)
    if s is None:
        return None
    try:
        return int(float(s))
    except ValueError:
        return None


def _clean_float(val: Any) -> float | None:
    s = _clean_str(val)
    if s is None:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def load_clinvar_hgmd_merge(
    excel_path: Path,
    sheet_name: str = "Clinvar_HGMD_merge",
) -> list[NormalizedAllele]:
    """Parse Clinvar_HGMD_merge workbook into canonical NormalizedAllele records."""
    rows = read_xlsx_sheet(excel_path, sheet_name)
    if len(rows) < 3:
        return []

    headers = [str(h).strip() if h is not None else "" for h in rows[1]]
    col_idx: dict[str, int] = {}
    for i, h in enumerate(headers):
        if h and h not in col_idx:
            col_idx[h] = i

    def get(row: list[Any], name: str, fallback_idx: int | None = None) -> Any:
        idx = col_idx.get(name, fallback_idx)
        if idx is None or idx >= len(row):
            return None
        return row[idx]

    alleles: list[NormalizedAllele] = []
    for row in rows[2:]:
        raw_c = _clean_str(get(row, "Nucleotide_Changes")) or _clean_str(get(row, "Name")) or _clean_str(row[0] if row else None)
        raw_p = _clean_str(get(row, "Protein.change")) or _clean_str(get(row, "Amino_Acid_Changes"))
        grch38_pos = _clean_int(get(row, "GRCh38Location"))
        grch38_chrom = _clean_str(get(row, "GRCh38Chromosome")) or "12"
        ref = _clean_str(get(row, "Ref"))
        alt = _clean_str(get(row, "Alt"))
        if not raw_c and grch38_pos is None:
            continue

        af_exome = _clean_float(get(row, "gnomAD_exome_ALL"))
        af_genome = _clean_float(get(row, "gnomAD_genome_ALL"))
        af_val = af_exome if af_exome is not None else af_genome
        pop = PopulationFrequency(
            source="merge_excel_gnomAD",
            version="baseline_20260312",
            dataset="exome" if af_exome is not None else ("genome" if af_genome is not None else "unknown"),
            af=af_val,
            status="OBSERVED" if af_val is not None else "NOT_REPORTED",
            descriptive_af_lt_001=(af_val < 0.01) if af_val is not None else None,
        )

        exon_val = extract_exon_number(_clean_str(get(row, "Exon")))
        allele = normalize_allele(
            raw_hgvs_c=raw_c,
            raw_hgvs_p=raw_p,
            grch38_chrom=grch38_chrom,
            grch38_pos=grch38_pos,
            grch38_ref=ref,
            grch38_alt=alt,
            rsid=_clean_str(get(row, "dbSNP.ID")) or _clean_str(get(row, "dbsnp150")),
            exon=exon_val,
            clinvar_vcv=_clean_str(get(row, "Accession")),
            clinvar_classification=_clean_str(get(row, "Germline.classification")),
            clinvar_review_status=_clean_str(get(row, "Germline.review.status")),
            clinvar_conditions=_clean_str(get(row, "Condition.s.")),
            hgmd_tag=_clean_str(get(row, "Tag")) or _clean_str(get(row, "reliable")),
            hgmd_disease=_clean_str(get(row, "Disease")) or _clean_str(get(row, "disease")),
            hgmd_publication_raw=_clean_str(get(row, "Publication")),
            population_freq=pop,
        )
        alleles.append(allele)
    return alleles


def summarize_merge_cohort(alleles: list[NormalizedAllele]) -> dict[str, Any]:
    """Compute baseline ClinVar vs HGMD discordance & pilot cohort statistics."""
    cv_counts = Counter(a.clinvar_classification or "NONE" for a in alleles)
    hgmd_counts = Counter(a.hgmd_tag or "NONE" for a in alleles)
    vus_dm = [
        a for a in alleles
        if a.clinvar_classification == "Uncertain significance"
        and a.hgmd_tag in {"DM", "DM?"}
    ]
    ex28_vus = [
        a for a in alleles
        if a.clinvar_classification == "Uncertain significance" and a.exon == 28
    ]
    return {
        "total_alleles": len(alleles),
        "with_hgmd_publications": sum(1 for a in alleles if a.hgmd_publications),
        "clinvar_vus_total": cv_counts.get("Uncertain significance", 0),
        "clinvar_vus_and_hgmd_dm_or_dmq": len(vus_dm),
        "clinvar_vus_and_hgmd_dm_with_pmid": sum(1 for a in vus_dm if a.hgmd_publications),
        "exon28_clinvar_vus": len(ex28_vus),
        "vwfp1_homologous_alleles": sum(1 for a in alleles if a.in_vwfp1_homologous_region),
        "top_clinvar_classes": cv_counts.most_common(8),
        "top_hgmd_tags": hgmd_counts.most_common(8),
    }


def select_pilot_vus_cohort(
    alleles: list[NormalizedAllele],
    *,
    exon_filter: int | None = 28,
    require_hgmd_dm: bool = False,
    limit: int = 100,
) -> list[NormalizedAllele]:
    """Select stratified pilot VUS cohort (default: Exon 28 ClinVar VUS)."""
    selected: list[NormalizedAllele] = []
    for a in alleles:
        if a.clinvar_classification != "Uncertain significance":
            continue
        if exon_filter is not None and a.exon != exon_filter:
            continue
        if require_hgmd_dm and a.hgmd_tag not in {"DM", "DM?"}:
            continue
        selected.append(a)
        if len(selected) >= limit:
            break
    return selected
