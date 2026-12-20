import json
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pytest

from vwf_agent.excel_ingest import read_xlsx_sheet
from vwf_agent.review_writeback import ReviewDecision, apply_review_writeback, load_review_decisions

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts import phase52_export_clinician_bundle as export


BOOK = export.DELIVERY / export.WORKBOOK
BRIEF = export.DELIVERY / export.BRIEF
MAIN = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL_ID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"


def _records(sheet, first_label):
    rows = read_xlsx_sheet(BOOK, sheet, reject_formulas=True)
    start = next(i for i, row in enumerate(rows) if row[1:2] == [first_label])
    fields = rows[start][1:]
    return [dict(zip(fields, row[1:])) for row in rows[start + 1:]]


@pytest.fixture(scope="module")
def local_snapshot():
    if not export.PHASE45.is_dir():
        pytest.skip("The local Phase 4.5 snapshot is not present")
    return export.PHASE45


def _read_json(directory, filename):
    return json.loads((directory / filename).read_bytes())


def test_five_tabs_and_unsigned_rows_match_the_review_contract():
    with ZipFile(BOOK) as package:
        workbook = ET.fromstring(package.read("xl/workbook.xml"))
    assert [sheet.attrib["name"] for sheet in workbook.find(MAIN + "sheets")] == [
        "总览_Summary", "50变异证据卡片_06A", "病例与家系证据_06B",
        "冲突与待复核清单_Conflicts", "专家签字模板_Signoff_Template",
    ]
    variants = _records(export.VARIANT_SHEET, "HGVS c.")
    cases = _records(export.CASE_SHEET, "病例 ID")
    assert len(variants) == len({row["allele_key"] for row in variants}) == 50
    assert {row["候选分类"] for row in variants} == {"VUS"}
    signoff = _records(export.SIGNOFF_SHEET, "target_type")
    assert tuple(signoff[0]) == tuple(ReviewDecision.model_fields)
    expected_targets = {
        *(("VARIANT_06A", row["变异卡 ID"]) for row in variants),
        *(("CASE_06B", row["病例 ID"]) for row in cases),
    }
    assert len(signoff) == len(expected_targets)
    assert {(row["target_type"], row["target_id"]) for row in signoff} == expected_targets
    for row in signoff:
        assert row["review_record_type"] == "HUMAN_REVIEW"
        assert all(value is None for field, value in row.items() if field not in export.SIGNOFF_METADATA)
    with pytest.raises(ValueError, match="No signed decision rows"):
        export.read_signoff_workbook(BOOK)


def test_workbook_details_and_totals_match_primary_json(local_snapshot):
    audit = _read_json(local_snapshot, "e2e_audit_summary.json")
    local = _read_json(local_snapshot, "local_cohorts_audit.json")
    source_variants = _read_json(local_snapshot, "variant_evidence_cards.json")
    source_cases = _read_json(local_snapshot, "case_family_evidence_table.json")
    source_conflicts = _read_json(local_snapshot, "review_conflict_log.json")
    variant_rows = _records(export.VARIANT_SHEET, "HGVS c.")
    cases = _records(export.CASE_SHEET, "病例 ID")
    conflicts = _records(export.CONFLICT_SHEET, "变异或病例")

    assert len(variant_rows) == len(source_variants) == audit["selected_allele_count"]
    assert {row["allele_key"]: row["HGVS c."] for row in variant_rows} == {
        allele["allele_key"]: allele["canonical_hgvs_c"] for allele in audit["variants"]
    }
    by_allele = {row["allele_key"]: row for row in variant_rows}
    for card in source_variants:
        row = by_allele[card["allele_key"]]
        assert row["变异卡 ID"] == card["card_id"]
        assert int(row["Tavtigian 分"]) == card["tavtigian_points"]
        assert int(row["采纳数"]) == len(card["adopted_evidence"])
        assert int(row["排除数"]) == len(card["excluded_evidence"])
    assert sum(int(row["采纳数"]) for row in variant_rows) == audit["adopted_evidence_count_after"]

    assert len(cases) == len(source_cases) == audit["case_family_row_count"]
    by_case = {row["病例 ID"]: row for row in cases}
    assert by_case.keys() == {case["case_uid"] for case in source_cases}
    for case in source_cases:
        row = by_case[case["case_uid"]]
        assert row["实验室表型"] == case["lab_phenotype"]
        assert row["作者最终亚型"] == case["author_final_subtype"]
    assert len(conflicts) == len(source_conflicts)
    assert {row["日志条目 ID"] for row in conflicts} == {entry["entry_id"] for entry in source_conflicts}

    overview = {tuple(row[1:4]) for row in read_xlsx_sheet(BOOK, export.SUMMARY_SHEET, reject_formulas=True)}
    assert ("跨论文疑似共享病例对", str(local["cross_paper_overlap_count"])) in {row[:2] for row in overview}
    for pair in local["cross_paper_overlaps"]:
        assert (pair["brno_case_uid"], pair["hoe_case_uid"], pair["reason"]) in overview


def test_brief_and_scope_reproduce_from_audited_inputs(local_snapshot):
    if not export.COVERAGE.is_file() or not export.MERGE.is_file():
        pytest.skip("The local Phase 4.3 coverage or VWF merge workbook is not present")
    packet, markdown = export.build_packet(local_snapshot, export.COVERAGE, export.MERGE)
    assert BRIEF.read_text(encoding="utf-8") == markdown
    overview = {tuple(row[1:4]) for row in read_xlsx_sheet(BOOK, export.SUMMARY_SHEET, reject_formulas=True)}
    for block in packet["summary_tables"]:
        for expected in block["rows"]:
            assert tuple(str(value) if isinstance(value, int) else value for value in expected) in overview


def test_deliverables_contain_no_credential_like_strings():
    assert export.credential_pattern_hits(BOOK) == 0
    assert export.credential_pattern_hits(BRIEF) == 0


def _completed_copy(destination, *, signed_by="SYNTHETIC_TEST_ONLY_REVIEWER", formula=False):
    with ZipFile(BOOK) as original, ZipFile(destination, "w") as edited:
        book = ET.fromstring(original.read("xl/workbook.xml"))
        sheet = next(sheet for sheet in book.find(MAIN + "sheets") if sheet.attrib["name"] == export.SIGNOFF_SHEET)
        rels_file = "xl/_rels/workbook.xml.rels"
        rels = ET.fromstring(original.read(rels_file))
        rel = next(rel for rel in rels if rel.attrib["Id"] == sheet.attrib[REL_ID])
        target = rel.attrib["Target"]
        sheet_file = target.lstrip("/") if target.startswith("/") else f"xl/{target}"
        # Test compatibility with absolute targets emitted by other XLSX writers.
        rel.set("Target", f"/{sheet_file}")
        cells = ET.fromstring(original.read(sheet_file))
        row = cells.find(f".//{MAIN}row[@r='8']")
        values = {
            "D": "VUS", "E": "VUS", "G": "VUS", "H": signed_by,
            "I": "2026-12-21T09:00:00+08:00", "J": "SYNTHETIC_TEST_ONLY",
        }
        for col, value in values.items():
            ref = f"{col}8"
            cell = row.find(f"{MAIN}c[@r='{ref}']")
            if cell is not None:
                row.remove(cell)
            if value is None:
                continue
            cell = ET.SubElement(row, MAIN + "c", r=ref)
            if formula and col == "G":
                ET.SubElement(cell, MAIN + "f").text = '"VUS"'
            else:
                cell.set("t", "inlineStr")
                ET.SubElement(ET.SubElement(cell, MAIN + "is"), MAIN + "t").text = value
        replacements = {rels_file: ET.tostring(rels), sheet_file: ET.tostring(cells)}
        for member in original.infolist():
            payload = replacements.get(member.filename)
            edited.writestr(member, original.read(member) if payload is None else payload)


def test_completed_xlsx_flows_through_phase51_without_changing_ai_output(tmp_path, local_snapshot):
    signed_workbook = tmp_path / "clinician_signed.xlsx"
    decision_json = tmp_path / "decisions.json"
    _completed_copy(signed_workbook)
    subprocess.run([
        sys.executable, str(Path(export.__file__).resolve()), "decisions",
        "--workbook", str(signed_workbook), "--output-json", str(decision_json),
    ], check=True, capture_output=True, text=True)
    decisions = load_review_decisions(decision_json)
    assert len(decisions) == 1
    assert decisions[0].signed_by == "SYNTHETIC_TEST_ONLY_REVIEWER"
    assert decisions[0].review_record_type == "SYNTHETIC_TEST_ONLY"
    output = tmp_path / "signed"
    audit = apply_review_writeback(local_snapshot, decisions, output)
    assert audit["changed_variant_card_count"] == 1
    assert audit["ai_payload_immutable"] and audit["source_unchanged"]
    assert audit["llm_calls"] == audit["source_http_calls"] == 0
    new_card = next(
        card for card in _read_json(output, "variant_evidence_cards.json")
        if card["card_id"] == decisions[0].target_id
    )
    assert new_card["expert_signoff"]["final_conclusion"] == "VUS"


@pytest.mark.parametrize(("overwrite", "error"), [
    ({"signed_by": None}, "signed_by"),
    ({"formula": True}, "Expected a literal cell value"),
])
def test_invalid_workbook_signature_is_rejected(tmp_path, overwrite, error):
    edited = tmp_path / "invalid.xlsx"
    _completed_copy(edited, **overwrite)
    with pytest.raises(ValueError, match=error):
        export.read_signoff_workbook(edited)
