"""Regression tests on the actual BRNO and Heart of Europe supplements."""

from __future__ import annotations

import json
from pathlib import Path
import socket
import sys
import urllib.request

import pytest

from vwf_agent.adapters import local_cohorts
from vwf_agent.adapters.local_cohorts import (
    group_overlapping_cases,
    load_local_cohort_dataset,
    match_cases_for_allele,
)
from vwf_agent.reporter import build_pilot_summary
from vwf_agent.rules_06a import evaluate_06a
from vwf_agent.schemas import CaseSubtypeCard06B, NormalizedAllele, RunManifest
from vwf_agent.store import sha256_file

PROJECT_ROOT = Path(__file__).resolve().parents[1]
COHORTS = PROJECT_ROOT / "data/cohorts"
BRNO = "BRNO_AppendixA_2019.pdf"
HOE = "HeartOfEurope_TableS1_2022.pdf"
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.phase45_local_cohorts_replay import replay_local_cohorts


@pytest.fixture(scope="module")
def real_dataset():
    if not all((COHORTS / filename).is_file() for filename in (BRNO, HOE)):
        pytest.skip("Local cohort PDF supplements are not present")
    return load_local_cohort_dataset(COHORTS)


def _case(dataset, uid):
    return next(case for case in dataset.cases if case.case_uid == uid)


def _lab(case, assay):
    return next(lab for lab in case.labs if (lab.assay_name_raw or lab.assay_name) == assay)


def test_brno_real_pdf_case_fields_and_page_continuation(real_dataset):
    stats = real_dataset.pdf_stats[BRNO]
    assert (stats["page_count"], stats["physical_row_count"], stats["unique_patient_count"]) == (17, 170, 166)
    assert stats["unique_family_count"] == 80
    assert stats["lab_phenotype_available_count"] == 0
    case = _case(real_dataset, "BRNO_F1_P1")
    assert case.source_pmid == "30722078"
    assert case.allele_keys == ["NM_000552.5:c.3614G>A"]
    assert case.author_final_subtype == "1 Vicenza"
    assert case.lab_phenotype is None
    assert case.zygosity == "HET"
    assert [_lab(case, assay).value for assay in (
        "FVIII:C", "VWF:Ag", "VWF:GPIb", "VWF:CB", "VWFpp", "HD-RIPA", "LD-RIPA",
    )] == [12, 15, 10, 26, 73, 16, 3]
    assert case.multimer_results[0].raw_text == "normal"
    cross_page = _case(real_dataset, "BRNO_F48_P105")
    assert "p.3-4" in cross_page.source_locator
    assert set(cross_page.allele_keys) == {
        "NM_000552.5:c.2435delC", "NM_000552.5:c.4751A>G",
    }


def test_hoe_real_pdf_preserves_phenotype_multimer_and_mlpa_columns(real_dataset):
    stats = real_dataset.pdf_stats[HOE]
    assert (stats["page_count"], stats["physical_row_count"], stats["unique_patient_count"]) == (6, 191, 191)
    assert list(stats["row_starts_by_page"].values()) == [35, 37, 34, 36, 36, 13]
    assert stats["unique_family_count"] == 118
    case = _case(real_dataset, "HOE_UPN113")
    assert case.family_id == "153"
    assert "p.4" in case.source_locator
    assert (case.lab_phenotype, case.author_final_subtype) == ("2M-GPIb", "1")
    assert (case.zygosity, case.phase) == ("COMPOUND_HET", "UNCONFIRMED")
    assert set(case.allele_keys) == {"NM_000552.5:c.3797C>T", "NM_000552.5:c.3835G>A"}
    assert [_lab(case, assay).value for assay in (
        "FVIII:C", "VWF:Ag", "VWF:GPIb", "VWF:CB", "VWFpp", "VWFpp/VWF:Ag",
    )] == [51, 28, 4, 20, 137, 4.89]
    assert [(mm.assay_method, mm.raw_text) for mm in case.multimer_results] == [
        ("in-house", "NHMWM"), ("Hydragel", "NHMWM"),
    ]
    missing_ratios = _case(real_dataset, "HOE_UPN9")
    assert _lab(missing_ratios, "FVIII:C/VWF:Ag").status == "MISSING"
    assert _lab(missing_ratios, "VWF:CB/VWF:Ag").value is None
    assert missing_ratios.lab_phenotype == missing_ratios.author_final_subtype == "3"
    assert missing_ratios.source_rows[0]["MLPA_large_deletion"] == "Exon 1–3"
    assert missing_ratios.source_rows[0]["MLPA_Genotype"] == "hom"
    assert missing_ratios.zygosity == "HOM"
    assert missing_ratios.multimer_results[0].hmwm_status == "ABSENT_ALL"


def test_brno_footnote_repeat_retains_both_locations_and_counts_once(real_dataset):
    stats = real_dataset.pdf_stats[BRNO]
    assert stats["duplicate_row_count"] == 4
    assert set(stats["footnote_duplicate_patient_ids"]) == {
        "BRNO_F2_P5", "BRNO_F5_P21", "BRNO_F38_P83", "BRNO_F48_P105",
    }
    case = _case(real_dataset, "BRNO_F38_P83")
    assert case.source_footnotes == ["£"]
    assert case.author_final_subtype == "3"
    assert case.zygosity == "HOM"
    assert len(case.source_rows) == 2
    assert "p.3" in case.source_locator
    assert "p.17" in case.merged_duplicate_locators[0]
    assert case.source_rows[1]["patient"].endswith("£")
    assert sum(c.case_uid == case.case_uid for c in real_dataset.cases) == 1


def test_suspected_overlap_groups_count_once_and_preserve_both_sources(real_dataset):
    pairs = {(row["brno_case_uid"], row["hoe_case_uid"]) for row in real_dataset.overlaps}
    assert pairs == {("BRNO_F26_P59", "HOE_UPN30"), ("BRNO_F28_P62", "HOE_UPN73")}
    assert "HOE_UPN30" in _case(real_dataset, "BRNO_F26_P59").cross_paper_overlap_ids
    assert "BRNO_F26_P59" in _case(real_dataset, "HOE_UPN30").cross_paper_overlap_ids
    groups = group_overlapping_cases(real_dataset.cases)
    assert len(groups) == 355
    assert sum(len(group) for group in groups) == 357
    assert sum(len(group) > 1 for group in groups) == 2


def test_source_annotation_conflicts_are_warned_and_coding_mismatch_blocks_protein_match(real_dataset):
    assert any("UNPARSED_HGVSC" in w and "c.6187C/T" in w for w in real_dataset.parsing_warnings)
    assert any("SOURCE_HGVS_POSITION_CONFLICT" in w and "UPN 128" in w for w in real_dataset.parsing_warnings)
    source = _case(real_dataset, "BRNO_F64_P128")
    # The printed protein label cannot identify a different nucleotide allele.
    other = NormalizedAllele(
        allele_key="NM_000552.5:c.3797C>T",
        canonical_hgvs_c="c.3797C>T", canonical_hgvs_p="p.Pro1266Leu",
    )
    assert match_cases_for_allele(other, [source]) == []


def test_missing_header_is_reported_and_python_fallback_keeps_page_breaks(monkeypatch):
    warnings = []
    assert local_cohorts._parse_brno_pdf_rows("Unrecognized table\f", warnings) == []
    assert warnings and "TABLE_HEADER_MISSING" in warnings[0]
    monkeypatch.setattr(local_cohorts.shutil, "which", lambda _: None)
    monkeypatch.setattr(local_cohorts, "extract_pdf_text_pages", lambda _: ["First", "Second"])
    text, error = local_cohorts.extract_pdf_text(Path("unused.pdf"))
    assert (text, error) == ("First\fSecond\f", None)


def test_phase45_zero_llm_http_and_cached_evidence_immutable(real_dataset, tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("Offline cohort replay attempted a prohibited external call or dotenv read")

    monkeypatch.setattr(socket.socket, "connect", forbidden)
    monkeypatch.setattr(urllib.request, "urlopen", forbidden)
    monkeypatch.setattr("vwf_agent.llm_extractor.extract_from_text_with_llm", forbidden)
    monkeypatch.setattr("vwf_agent.env_loader.load_dotenv_if_present", forbidden)

    source = tmp_path / "baseline"
    source.mkdir()
    allele = NormalizedAllele(
        allele_key="NM_000552.5:c.4000C>T", canonical_hgvs_c="c.4000C>T",
        canonical_hgvs_p="p.Arg1334Trp",
    )
    overlapping_allele = NormalizedAllele(
        allele_key="NM_000552.5:c.4021C>T", canonical_hgvs_c="c.4021C>T",
    )
    alleles = [allele, overlapping_allele]
    cards = [
        evaluate_06a(
            allele=target, disease_subtype="VWD_UNSPECIFIED",
            inheritance_mode="UNSPECIFIED", evidence_items=[],
        )
        for target in alleles
    ]
    cached_case = CaseSubtypeCard06B(
        case_uid="cached-identity-unconfirmed", cohort_id="PMC9581583",
        allele_keys=[allele.allele_key], source_pmid="36299619",
        source_locator="Cached publication statement",
        agent_candidate_subtype="NEEDS_REVIEW", confidence="NEEDS_REVIEW",
    )
    summary = {
        "run_id": "synthetic-baseline", "variants": [a.model_dump(mode="json") for a in alleles],
        "predictor_slice_status": "CONFIGURED",
    }
    manifest = RunManifest(
        run_id="synthetic-baseline", generated_at_iso="2026-12-20T00:00:00Z",
        execution_mode="deterministic", frozen_rules={},
        n_alleles=2, n_cases=1, n_06a_cards=2, n_06b_cards=1,
    )
    pilot = build_pilot_summary(
        run_id="synthetic-baseline", alleles=alleles, cards_06a=cards, cards_06b=[cached_case],
    )
    for name, value in {
        "e2e_audit_summary.json": summary,
        "manifest.json": manifest.model_dump(),
        "pilot_summary_report.json": pilot.model_dump(),
        "variant_evidence_cards.json": [card.model_dump() for card in cards],
        "case_family_evidence_table.json": [cached_case.model_dump()],
        "review_conflict_log.json": [],
        "receipts.json": [],
    }.items():
        (source / name).write_text(json.dumps(value), encoding="utf-8")
    source_hashes = {p.name: sha256_file(p) for p in source.iterdir()}

    output = tmp_path / "phase45"
    audit = replay_local_cohorts(source, COHORTS, output)
    assert audit["llm_calls"] == audit["source_http_calls"] == 0
    assert audit["matched_pilot_variant_count"] == 2
    assert audit["matched_source_patient_count"] == 7
    assert audit["matched_independent_case_count"] == 6
    assert audit["matched_cross_paper_overlap_group_count"] == 1
    assert audit["case_evidence_comparison"]["cached_same_paper_case_count_held"] == 1
    assert audit["cached_same_paper_cases_held_for_identity_review"][0]["cached_card"] == cached_case.model_dump()
    assert {p.name: sha256_file(p) for p in source.iterdir()} == source_hashes
    for filename in ("variant_evidence_cards.json", "receipts.json"):
        assert (output / filename).read_bytes() == (source / filename).read_bytes()
    cases = json.loads((output / "case_family_evidence_table.json").read_text())
    by_uid = {case["case_uid"]: case for case in cases}
    assert len(by_uid) == 6
    assert {"HOE_UPN10", "HOE_UPN11", "HOE_UPN30"} <= by_uid.keys()
    assert "BRNO_F26_P59" not in by_uid
    assert by_uid["HOE_UPN30"]["cross_paper_overlap_ids"] == ["BRNO_F26_P59"]
    assert {record["case_uid"] for record in by_uid["HOE_UPN30"]["local_cohort_records"]} == {
        "HOE_UPN30", "BRNO_F26_P59",
    }
    assert by_uid["HOE_UPN30"]["human_review_required"]
    assert all(by_uid[uid]["human_review_required"] for uid in ("HOE_UPN10", "HOE_UPN11"))
    assert all(case["local_cohort_records"] for case in cases)
    assert json.loads((output / "e2e_audit_summary.json").read_text())["source_http_calls"] == 0
    with pytest.raises(FileExistsError):
        replay_local_cohorts(source, COHORTS, output)
