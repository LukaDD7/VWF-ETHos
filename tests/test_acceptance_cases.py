"""Acceptance & invariant test suite covering ALL 4 Public Use Cases (UC-09..12)
and ALL 5 Rule Test Cases (RC-13..17) from the revised Excel specification
(VWF_Agent_API接入清单_规则与验收修订版2026-12-18.xlsx), plus end-to-end
state machine & deliverable export verification.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from pydantic import ValidationError

from vwf_agent.llm_extractor import deduplicate_cases, extract_from_text_with_llm
from vwf_agent.normalize import (
    convert_legacy_mature_protein,
    deduplicate_literature_pmids,
    generate_search_aliases,
    normalize_allele,
)
from vwf_agent.rules_06a import evaluate_06a
from vwf_agent.rules_06b import evaluate_06b
from vwf_agent.schemas import (
    CaseFamilyRecord,
    EvidenceItem,
    GatewayRouteSpec,
    LabMeasurement,
    MultimerResult,
    PopulationFrequency,
)
from vwf_agent.state_machine import AssessmentTarget, VwfReassessmentPipeline


# ---------------------------------------------------------------------------
# UC-09: Same rsID, different alleles (rs61749370: c.3797C>T vs c.3797C>A)
# ---------------------------------------------------------------------------

def test_uc09_same_rsid_different_alleles_and_legacy_offset() -> None:
    # Pro503Leu (+763) -> p.Pro1266Leu
    conv_p, ok, err = convert_legacy_mature_protein("Pro503Leu", expected_ref_aa="Pro")
    assert ok is True
    assert err is None
    assert conv_p == "p.Pro1266Leu"

    # R543W (+763) -> p.Arg1306Trp
    conv_r, ok_r, _ = convert_legacy_mature_protein("R543W", expected_ref_aa="Arg")
    assert ok_r is True
    assert conv_r == "p.Arg1306Trp"

    allele_t = normalize_allele(
        raw_hgvs_c="c.3797C>T",
        raw_hgvs_p="p.Pro1266Leu",
        legacy_mature_protein="Pro503Leu",
        expected_ref_aa="Pro",
        rsid="rs61749370",
        exon=28,
    )
    allele_a = normalize_allele(
        raw_hgvs_c="c.3797C>A",
        raw_hgvs_p="p.Pro1266Gln",
        rsid="rs61749370",
        exon=28,
    )

    assert allele_t.allele_key != allele_a.allele_key
    assert allele_t.in_vwfp1_homologous_region is True
    aliases_t = generate_search_aliases(allele_t)
    assert "rs61749370" in aliases_t
    assert "c.3797C>T" in aliases_t
    assert "P1266L" in aliases_t
    assert "Pro503Leu" in aliases_t

    # Evidence for c.3797C>A MUST NOT bleed into c.3797C>T evaluation
    ev_wrong_allele = EvidenceItem(
        evidence_id="EV_WRONG_ALLELE",
        allele_key=allele_a.allele_key,
        category="CASE_SEGREGATION",
        code="PS4",
        direction="PATHOGENIC",
        strength="STRONG",
        dedup_entity_key="CASE:WRONG_ALLELE_1",
        source_type="ORIGINAL_PAPER",
        source_pmid="12345678",
        source_locator="Table 1",
    )
    card = evaluate_06a(
        allele=allele_t,
        disease_subtype="VWD_2B",
        inheritance_mode="AD",
        evidence_items=[ev_wrong_allele],
    )
    assert len(card.adopted_evidence) == 0
    assert len(card.excluded_evidence) == 1
    assert "ALLELE_KEY_MISMATCH" in (card.excluded_evidence[0].exclusion_reason or "")

    # PMID deduplicated at literature layer while distinct cases in same paper stay separate
    assert deduplicate_literature_pmids(["16985174", "16985174", "30722078"]) == ["16985174", "30722078"]


# ---------------------------------------------------------------------------
# UC-10: Same family Type 1 & Type 3 (BRNO-VWD Appendix A Family 38)
# ---------------------------------------------------------------------------

def test_uc10_brno_family38_type1_and_type3_and_duplicate_merge() -> None:
    allele_del = normalize_allele(raw_hgvs_c="c.2435delC", raw_hgvs_p="p.Pro812ArgfsTer31", exon=18)

    case81 = CaseFamilyRecord(
        case_uid="BRNO_F38_P81",
        cohort_id="BRNO-VWD",
        family_id="38",
        patient_id="81",
        allele_keys=[allele_del.allele_key],
        zygosity="HET",
        abnormal_bleeding_history=True,
        labs=[
            LabMeasurement(assay_name="VWF:Ag", value=28.0, unit="IU/dL", status="OBSERVED"),
            LabMeasurement(assay_name="VWF:GPIb", value=25.0, unit="IU/dL", status="OBSERVED"),
        ],
        multimer_results=[MultimerResult(assay_method="SDS-agarose", hmwm_status="NORMAL")],
        author_final_subtype="1",
        source_pmid="30722078",
        source_locator="Appendix A, Type 1 table, Family 38, P81",
    )
    case82 = CaseFamilyRecord(
        case_uid="BRNO_F38_P82",
        cohort_id="BRNO-VWD",
        family_id="38",
        patient_id="82",
        allele_keys=[allele_del.allele_key],
        zygosity="HET",
        abnormal_bleeding_history=True,
        labs=[
            LabMeasurement(assay_name="VWF:Ag", value=22.0, unit="IU/dL", status="OBSERVED"),
            LabMeasurement(assay_name="VWF:GPIb", value=20.0, unit="IU/dL", status="OBSERVED"),
        ],
        multimer_results=[MultimerResult(assay_method="SDS-agarose", hmwm_status="NORMAL")],
        author_final_subtype="1",
        source_pmid="30722078",
        source_locator="Appendix A, Type 1 table, Family 38, P82",
    )
    # Case 83 appears twice across sub-tables (footnote £)
    case83_dup1 = CaseFamilyRecord(
        case_uid="BRNO_F38_P83",
        cohort_id="BRNO-VWD",
        family_id="38",
        patient_id="83",
        allele_keys=[allele_del.allele_key],
        zygosity="HOM",
        labs=[
            LabMeasurement(assay_name="VWF:Ag", value=0.0, unit="IU/dL", status="BELOW_LOD", pre_treatment=True),
            LabMeasurement(assay_name="VWF:GPIb", value=0.0, unit="IU/dL", status="BELOW_LOD", pre_treatment=True),
            LabMeasurement(assay_name="FVIII:C", value=3.0, unit="IU/dL", status="OBSERVED", pre_treatment=True),
        ],
        multimer_results=[MultimerResult(assay_method="SDS-agarose", hmwm_status="ABSENT_ALL")],
        author_final_subtype="3",
        source_pmid="30722078",
        source_locator="Appendix A, Type 1 family cross-ref (£), Family 38, P83",
    )
    case83_dup2 = case83_dup1.model_copy(
        update={"source_locator": "Appendix A, Type 3 table, Family 38, P83"}
    )

    deduped = deduplicate_cases([case81, case82, case83_dup1, case83_dup2])
    assert len(deduped) == 3
    p83 = [c for c in deduped if c.case_uid == "BRNO_F38_P83"][0]
    assert len(p83.merged_duplicate_locators) == 1

    cards = {c.case_uid: evaluate_06b(c) for c in deduped}
    assert cards["BRNO_F38_P81"].agent_candidate_subtype == "TYPE_1"
    assert cards["BRNO_F38_P82"].agent_candidate_subtype == "TYPE_1"
    assert cards["BRNO_F38_P83"].agent_candidate_subtype == "TYPE_3"
    assert cards["BRNO_F38_P83"].zygosity == "HOM"


# ---------------------------------------------------------------------------
# UC-11: Lab phenotype vs Author final subtype (Heart of Europe UPN 189)
# ---------------------------------------------------------------------------

def test_uc11_heart_of_europe_upn189_preserves_dual_columns_and_multimers() -> None:
    allele = normalize_allele(raw_hgvs_c="c.3430T>G", raw_hgvs_p="p.Trp1144Gly", exon=26)
    upn189 = CaseFamilyRecord(
        case_uid="HOE_UPN189",
        cohort_id="Heart_of_Europe",
        patient_id="189",
        allele_keys=[allele.allele_key],
        zygosity="HET",
        abnormal_bleeding_history=True,
        labs=[
            LabMeasurement(assay_name="VWF:Ag", value=25.0, unit="IU/dL", status="OBSERVED"),
            LabMeasurement(assay_name="VWF:GPIb", value=22.0, unit="IU/dL", status="OBSERVED"),
        ],
        multimer_results=[
            MultimerResult(assay_method="in-house", hmwm_status="ABNORMAL_SUBBAND", raw_text="2A/IIE pattern"),
            MultimerResult(assay_method="Hydragel", hmwm_status="NORMAL", raw_text="NHMWM"),
        ],
        lab_phenotype="1",
        author_final_subtype="2A/IIE",
        source_pmid="36299619",
        source_locator="Supplementary Table S1, UPN 189",
    )
    card = evaluate_06b(upn189)
    # Must preserve BOTH lab_phenotype and author_final_subtype without collapsing
    assert card.lab_phenotype == "1"
    assert card.author_final_subtype == "2A/IIE"
    assert len(upn189.multimer_results) == 2


# ---------------------------------------------------------------------------
# UC-12: Missing phenotype & subtype (France CRMW Table 2 Case 7)
# ---------------------------------------------------------------------------

def test_uc12_crmw_case7_missing_multimer_and_attachment_status() -> None:
    case7 = CaseFamilyRecord(
        case_uid="CRMW_T2_CASE7",
        cohort_id="France_CRMW",
        patient_id="7",
        zygosity="HET",
        labs=[
            LabMeasurement(assay_name="VWF:Ag", value=55.0, unit="IU/dL", status="OBSERVED"),
            LabMeasurement(assay_name="VWF:RCo", value=52.0, unit="IU/dL", status="OBSERVED"),
        ],
        multimer_results=[MultimerResult(assay_method="SDS-agarose", status="NOT_REPORTED", hmwm_status="MISSING")],
        author_final_subtype="Unclassified",
        source_pmid="26986123",
        source_locator="Main text Table 2, Case 7",
        attachment_access_status="UNAVAILABLE",
    )
    card = evaluate_06b(case7)
    assert card.agent_candidate_subtype == "UNCLASSIFIED"
    assert card.human_review_required is True
    assert card.attachment_access_status == "UNAVAILABLE"
    assert "VWF_MULTIMER_ANALYSIS" in card.missing_tests


# ---------------------------------------------------------------------------
# RC-13: Correlated evidence deduplication (same case/assay & REVEL/AM/CADD)
# ---------------------------------------------------------------------------

def test_rc13_deduplicate_primary_entity_and_correlated_predictors() -> None:
    allele = normalize_allele(raw_hgvs_c="c.4121G>A", raw_hgvs_p="p.Arg1374His", exon=28)
    items = [
        # Same functional assay reported in original paper, ClinVar, HGMD, and review
        EvidenceItem(
            evidence_id="FUNC_ORIG",
            allele_key=allele.allele_key,
            category="FUNCTIONAL",
            code="PS3",
            direction="PATHOGENIC",
            strength="STRONG",
            dedup_entity_key="EXP:R1374H_HEK293_2015",
            source_type="ORIGINAL_PAPER",
            source_pmid="25000001",
            source_locator="Fig 3",
            functional_controls_adequate=True,
        ),
        EvidenceItem(
            evidence_id="FUNC_REVIEW_DUP",
            allele_key=allele.allele_key,
            category="FUNCTIONAL",
            code="PS3",
            direction="PATHOGENIC",
            strength="STRONG",
            dedup_entity_key="EXP:R1374H_HEK293_2015",
            source_type="REVIEW_PAPER",
            source_pmid="30000002",
            source_locator="Table 2",
        ),
        EvidenceItem(
            evidence_id="HGMD_DM_LABEL",
            allele_key=allele.allele_key,
            category="DATABASE_LABEL",
            code="HGMD_DM",
            direction="PATHOGENIC",
            strength="SUPPORTING",
            dedup_entity_key="HGMD:CM0001",
            source_type="HGMD_ENTRY",
            source_locator="HGMD Pro",
            is_database_label_only=True,
        ),
        # Three correlated missense predictors -> must count at most ONCE
        EvidenceItem(
            evidence_id="PRED_REVEL",
            allele_key=allele.allele_key,
            category="COMPUTATIONAL",
            code="PP3",
            direction="PATHOGENIC",
            strength="SUPPORTING",
            dedup_entity_key="PRED:REVEL",
            predictor_family="MISSENSE_INSILICO",
            source_type="PREDICTOR",
            source_locator="REVEL=0.92",
        ),
        EvidenceItem(
            evidence_id="PRED_AM",
            allele_key=allele.allele_key,
            category="COMPUTATIONAL",
            code="PP3",
            direction="PATHOGENIC",
            strength="SUPPORTING",
            dedup_entity_key="PRED:ALPHAMISSENSE",
            predictor_family="MISSENSE_INSILICO",
            source_type="PREDICTOR",
            source_locator="AlphaMissense=0.98",
        ),
        EvidenceItem(
            evidence_id="PRED_CADD",
            allele_key=allele.allele_key,
            category="COMPUTATIONAL",
            code="PP3",
            direction="PATHOGENIC",
            strength="SUPPORTING",
            dedup_entity_key="PRED:CADD",
            predictor_family="MISSENSE_INSILICO",
            source_type="PREDICTOR",
            source_locator="CADD=28.4",
        ),
    ]
    card = evaluate_06a(
        allele=allele,
        disease_subtype="VWD_2M",
        inheritance_mode="AD",
        evidence_items=items,
    )
    adopted_ids = {e.evidence_id for e in card.adopted_evidence}
    assert adopted_ids == {"FUNC_ORIG", "PRED_REVEL"}
    assert len(card.excluded_evidence) == 4
    reasons = {e.evidence_id: e.exclusion_reason for e in card.excluded_evidence}
    assert reasons["HGMD_DM_LABEL"] == "DATABASE_LABEL_NOT_PRIMARY_EVIDENCE"
    assert (reasons["FUNC_REVIEW_DUP"] or "").startswith("DUPLICATE_PRIMARY_ENTITY_OF:")
    assert (reasons["PRED_AM"] or "").startswith("CORRELATED_PREDICTOR_ALREADY_COUNTED:")
    assert (reasons["PRED_CADD"] or "").startswith("CORRELATED_PREDICTOR_ALREADY_COUNTED:")
    # Tavtigian auxiliary: PS3 (+4) + PP3 (+1) = 5 -> VUS
    assert card.tavtigian_points == 5
    assert card.tavtigian_auxiliary_class == "VUS"


# ---------------------------------------------------------------------------
# RC-14: Low-coverage gnomAD absence in VWFP1 Exon 28 blocks PM2
# ---------------------------------------------------------------------------

def test_rc14_vwfp1_low_coverage_absence_blocks_pm2() -> None:
    pop = PopulationFrequency(
        source="gnomAD_v4",
        version="v4.1",
        qc_pass=False,
        ac=0,
        an=1200,
        af=0.0,
        coverage_adequate=False,
        an_adequate=False,
        status="NOT_DETECTED",
        descriptive_af_lt_001=True,
    )
    allele = normalize_allele(
        raw_hgvs_c="c.4000G>A",
        raw_hgvs_p="p.Gly1334Arg",
        exon=28,
        population_freq=pop,
    )
    assert allele.in_vwfp1_homologous_region is True

    pm2_item = EvidenceItem(
        evidence_id="EV_PM2",
        allele_key=allele.allele_key,
        category="POPULATION",
        code="PM2_Supporting",
        direction="PATHOGENIC",
        strength="SUPPORTING",
        dedup_entity_key="GNOMAD:v4.1",
        source_type="GNOMAD",
        source_locator="gnomAD v4.1 chr12",
        low_coverage_or_insufficient_an=True,
    )
    card = evaluate_06a(
        allele=allele,
        disease_subtype="VWD_2A",
        inheritance_mode="AD",
        evidence_items=[pm2_item],
    )
    assert len(card.adopted_evidence) == 0
    assert card.excluded_evidence[0].exclusion_reason == "VWFP1_LOW_COVERAGE_OR_INSUFFICIENT_AN"
    assert any("PM2_PENDING_COVERAGE_VERIFICATION" in m for m in card.missing_evidence)
    assert card.candidate_class == "VUS"


# ---------------------------------------------------------------------------
# RC-15: Conflicting evidence cannot be masked by net score
# ---------------------------------------------------------------------------

def test_rc15_conflicting_evidence_escalates_to_human_review() -> None:
    allele = normalize_allele(raw_hgvs_c="c.3922C>T", raw_hgvs_p="p.Arg1308Cys", exon=28)
    items = [
        EvidenceItem(
            evidence_id="EV_PS3",
            allele_key=allele.allele_key,
            category="FUNCTIONAL",
            code="PS3",
            direction="PATHOGENIC",
            strength="STRONG",
            dedup_entity_key="EXP:1",
            source_type="ORIGINAL_PAPER",
            source_locator="Fig 2",
            functional_controls_adequate=True,
        ),
        EvidenceItem(
            evidence_id="EV_PM1",
            allele_key=allele.allele_key,
            category="DOMAIN_HOTSPOT",
            code="PM1",
            direction="PATHOGENIC",
            strength="MODERATE",
            dedup_entity_key="HOTSPOT:A1",
            source_type="ORIGINAL_PAPER",
            source_locator="GN081",
        ),
        EvidenceItem(
            evidence_id="EV_BS1",
            allele_key=allele.allele_key,
            category="POPULATION",
            code="BS1",
            direction="BENIGN",
            strength="STRONG",
            dedup_entity_key="GNOMAD:BS1",
            source_type="GNOMAD",
            source_locator="gnomAD grpmax",
        ),
    ]
    card = evaluate_06a(
        allele=allele,
        disease_subtype="VWD_2B",
        inheritance_mode="AD",
        evidence_items=items,
    )
    assert card.human_review_required is True
    assert card.status == "NEEDS_HUMAN_REVIEW"
    assert len(card.conflicts) >= 1
    assert card.candidate_class == "VUS"
    # Both directions preserved in adopted_evidence
    dirs = {e.direction for e in card.adopted_evidence}
    assert dirs == {"PATHOGENIC", "BENIGN"}


# ---------------------------------------------------------------------------
# RC-16: Suspected 2B & anti-circularity guard
# ---------------------------------------------------------------------------

def test_rc16_suspected_2b_and_no_circular_vus_reasoning() -> None:
    allele = normalize_allele(raw_hgvs_c="c.3946G>A", raw_hgvs_p="p.Val1316Met", exon=28)
    case_2b = CaseFamilyRecord(
        case_uid="CASE_SUSPECT_2B",
        cohort_id="PILOT",
        allele_keys=[allele.allele_key],
        zygosity="HET",
        is_target_variant_vus_under_test=True,
        targeted_2b_genetics_interpretable=True,  # Must be blocked by anti-circularity!
        labs=[
            LabMeasurement(assay_name="LD-RIPA", text_value="enhanced at 0.5 mg/mL", status="OBSERVED"),
            LabMeasurement(assay_name="PLATELET_COUNT", value=95.0, unit="10^9/L", status="OBSERVED"),
        ],
        source_locator="Case report p.4",
    )
    sub_card = evaluate_06b(case_2b)
    assert sub_card.agent_candidate_subtype == "SUSPECTED_2B"
    assert sub_card.human_review_required is True
    assert any("GP1BA" in d for d in sub_card.differential_notes)

    # Also test 06A rejects circular subtype evidence
    circular_ev = EvidenceItem(
        evidence_id="EV_CIRC_2B",
        allele_key=allele.allele_key,
        category="CASE_SEGREGATION",
        code="PP4",
        direction="PATHOGENIC",
        strength="MODERATE",
        dedup_entity_key="CASE:SUSPECT_2B",
        source_type="ORIGINAL_PAPER",
        source_locator="Case report p.4",
        circular_subtype_source=True,
    )
    p_card = evaluate_06a(
        allele=allele,
        disease_subtype="VWD_2B",
        inheritance_mode="AD",
        evidence_items=[circular_ev],
    )
    assert len(p_card.adopted_evidence) == 0
    assert p_card.excluded_evidence[0].exclusion_reason == "CIRCULAR_SUBTYPE_EVIDENCE_FORBIDDEN"


# ---------------------------------------------------------------------------
# RC-17: 2N decoupled conclusions (case 2N phenotype vs single-allele VUS)
# ---------------------------------------------------------------------------

def test_rc17_type2n_decoupled_case_phenotype_and_allele_status() -> None:
    allele = normalize_allele(raw_hgvs_c="c.2561G>A", raw_hgvs_p="p.Arg854Gln", exon=20)
    case_2n = CaseFamilyRecord(
        case_uid="CASE_2N_01",
        cohort_id="PILOT",
        allele_keys=[allele.allele_key],
        zygosity="COMPOUND_HET",
        phase="UNCONFIRMED",
        labs=[
            LabMeasurement(assay_name="VWF:Ag", value=80.0, unit="IU/dL", status="OBSERVED"),
            LabMeasurement(assay_name="FVIII:C", value=18.0, unit="IU/dL", status="OBSERVED"),
            LabMeasurement(assay_name="VWF:FVIIIB", text_value="markedly impaired", status="OBSERVED"),
        ],
        source_locator="Table 1, Case 2N-01",
    )
    sub_card = evaluate_06b(case_2n)
    # Case-level 2N phenotype is supported
    assert sub_card.agent_candidate_subtype == "TYPE_2N"
    assert sub_card.confidence == "CONFIRMED_CANDIDATE"

    # Allele-level 06A PM3 (trans phase) must wait for phase confirmation
    pm3_unconfirmed = EvidenceItem(
        evidence_id="EV_PM3",
        allele_key=allele.allele_key,
        category="ALLELIC_PHASE",
        code="PM3",
        direction="PATHOGENIC",
        strength="MODERATE",
        dedup_entity_key="CASE:2N_01_PHASE",
        source_type="ORIGINAL_PAPER",
        source_locator="Table 1",
        depends_on_unconfirmed_phase=True,
        phase_status="UNCONFIRMED",
    )
    p_card = evaluate_06a(
        allele=allele,
        disease_subtype="VWD_2N",
        inheritance_mode="AR",
        evidence_items=[pm3_unconfirmed],
    )
    assert p_card.rule_set_id == "CLINGEN_VWD_GN090_V1_0"
    assert p_card.candidate_class == "VUS"
    assert p_card.excluded_evidence[0].exclusion_reason == "PHASE_UNCONFIRMED_AWAITING_INDEPENDENT_EVIDENCE"


# ---------------------------------------------------------------------------
# End-to-end Pipeline, Fable Example (4+2=6 vs 1+2=3), & Strict Wire Invariants
# ---------------------------------------------------------------------------

def test_fable_functional_control_downgrade_example() -> None:
    allele = normalize_allele(raw_hgvs_c="c.4120C>T", raw_hgvs_p="p.Arg1374Cys", exon=28)
    pm = EvidenceItem(
        evidence_id="EV_PM1",
        allele_key=allele.allele_key,
        category="DOMAIN_HOTSPOT",
        code="PM1",
        direction="PATHOGENIC",
        strength="MODERATE",
        dedup_entity_key="HOTSPOT:1",
        source_type="ORIGINAL_PAPER",
        source_locator="GN081",
    )
    ps3_good = EvidenceItem(
        evidence_id="EV_PS3",
        allele_key=allele.allele_key,
        category="FUNCTIONAL",
        code="PS3",
        direction="PATHOGENIC",
        strength="STRONG",
        dedup_entity_key="EXP:GOOD",
        source_type="FUNCTIONAL_ASSAY",
        source_locator="Fig 1",
        functional_controls_adequate=True,
    )
    card_good = evaluate_06a(
        allele=allele, disease_subtype="VWD_2M", inheritance_mode="AD", evidence_items=[ps3_good, pm]
    )
    assert card_good.candidate_class == "LP"
    assert card_good.tavtigian_points == 6

    ps3_weak_ctrl = ps3_good.model_copy(update={"functional_controls_adequate": False})
    card_weak = evaluate_06a(
        allele=allele, disease_subtype="VWD_2M", inheritance_mode="AD", evidence_items=[ps3_weak_ctrl, pm]
    )
    assert card_weak.candidate_class == "VUS"
    assert card_weak.tavtigian_points == 3


def test_end_to_end_state_machine_and_deliverables(tmp_path: Path) -> None:
    allele = normalize_allele(
        raw_hgvs_c="c.3797C>T",
        raw_hgvs_p="p.Pro1266Leu",
        rsid="rs61749370",
        exon=28,
        clinvar_classification="Uncertain significance",
        hgmd_tag="DM",
        hgmd_disease="von Willebrand disease 2B",
    )
    bundle, receipt = extract_from_text_with_llm(
        call_key="dry-1",
        source_pmid="30722078",
        allele_key=allele.allele_key,
        passage_text="Sample passage",
        execute=False,
    )
    assert bundle is None
    assert receipt.status == "DRY_RUN"

    pipe = VwfReassessmentPipeline(run_id="test-run-01", output_dir=tmp_path)
    res = pipe.run(
        targets=[AssessmentTarget(allele=allele, disease_subtype="VWD_2B", inheritance_mode="AD")],
        cases=[],
        receipts=[receipt],
    )
    for fname in (
        "manifest.json",
        "receipts.json",
        "variant_evidence_cards.json",
        "variant_evidence_cards.csv",
        "case_family_evidence_table.json",
        "case_family_evidence_table.csv",
        "review_conflict_log.json",
        "pilot_summary_report.json",
        "pilot_summary_report.md",
    ):
        assert (tmp_path / fname).exists()

    summary = json.loads((tmp_path / "pilot_summary_report.json").read_text(encoding="utf-8"))
    assert summary["baseline_vus_denominator"] == 1
    assert summary["reassessment_pending_count"] == 1
    assert summary["expert_signed_upgraded_p_lp"] == 0
    assert summary["vwfp1_flagged_allele_count"] == 1


def test_wire_forbids_extra_fields_and_blocks_dashscope() -> None:
    with pytest.raises(ValidationError):
        GatewayRouteSpec(base_url="http://106.14.38.45:10006/v1", undeclared_field="boom")  # type: ignore[call-arg]

    with pytest.raises(ValueError, match="DashScope"):
        extract_from_text_with_llm(
            call_key="bad-route",
            source_pmid="1",
            allele_key="k",
            passage_text="x",
            route=GatewayRouteSpec(base_url="https://dashscope.aliyuncs.com/compatible-mode/v1"),
            execute=True,
        )
