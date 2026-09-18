from pathlib import Path

import pandas as pd

from src.vwd_clinical_agent.schemas import VariantContext
from src.vwd_clinical_agent.tools.computational_panel import LocalComputationalPanelProvider
from src.vwd_clinical_agent.tools.computational_fhir import ComputationalPanelFHIRProvider


ROOT = Path(__file__).resolve().parents[2]


def test_existing_alphagenome_and_boltz_evidence_are_embedded() -> None:
    provider = LocalComputationalPanelProvider(ROOT)
    variant = VariantContext(
        source_row_id="CASE_T1_001",
        variant_index=1,
        gene="VWF",
        hgvs_c="c.4499C>T",
        hgvs_p="p.Ala1500Val",
        genome_build="GRCh38",
        hg38_chromosome="chr12",
        hg38_position=6018919,
        hg38_ref="G",
        hg38_alt="A",
        alphagenome_request_status="READY",
        boltz_request_status="READY",
    )
    items, status = provider.collect(patient_id="CASE_T1_001", variant=variant)
    assert {item.source for item in items} == {
        "alphagenome_full_profile",
        "boltz2_functional_panel",
        "md_targeted_panel",
    }
    assert status["alphagenome"] == "returned_full_profile_embedded"
    assert status["boltz"] == "returned_panel_embedded"
    assert status["md"] == "returned_panel_embedded"
    alpha = next(item for item in items if item.source == "alphagenome_full_profile")
    assert any("research-only" in limitation.casefold() for limitation in alpha.limitations)
    assert alpha.computational_payload["batch_statistics_included"] is False
    assert alpha.computational_payload["scope"] == "queried_case_and_matched_REF_only"
    bundle = ComputationalPanelFHIRProvider().collect(
        patient_id="CASE_T1_001", variant=variant, items=items, statuses=status,
    )
    alpha_observation = next(
        resource for resource in bundle.resources("Observation")
        if (resource.get("code") or {}).get("text") == "alphagenome computational result"
    )
    component_names = {(component.get("code") or {}).get("text") for component in alpha_observation["component"]}
    assert "batch-statistics-included" in component_names
    assert "alphagenome.rna_seq" in component_names


def test_case_t1_007_vwf_splice_variant_is_model_ready_despite_f8_comorbidity() -> None:
    provider = LocalComputationalPanelProvider(ROOT)
    variant = VariantContext(
        source_row_id="CASE_T1_007",
        variant_index=1,
        gene="VWF",
        hgvs_c="c.3379+1G>A",
        genome_build="GRCh38",
        hg38_chromosome="chr12",
        hg38_position=6023630,
        hg38_ref="C",
        hg38_alt="T",
        alphagenome_request_status="READY",
        boltz_request_status="NOT_APPLICABLE_NON_MISSENSE",
    )
    items, status = provider.collect(patient_id="CASE_T1_007", variant=variant)
    assert [item.source for item in items] == ["alphagenome_full_profile"]
    assert status["alphagenome"] == "returned_full_profile_embedded"
    assert status["boltz"] == "NOT_APPLICABLE_NON_MISSENSE"
    assert status["md"] == "not_modelable"


def test_returned_multi_variant_evidence_is_variant_specific(tmp_path, monkeypatch) -> None:
    returned = tmp_path / "returned.csv"
    pd.DataFrame([
        {
            "case_id": "CASE_T2B_005", "source": "alphagenome_full_profile",
            "source_record_id": "CASE_T2B_005_VARIANT_1:alphagenome-full-profile",
            "query": "chr12:6019036:G>T", "conclusion": "A1461D alpha",
        },
        {
            "case_id": "CASE_T2B_005", "source": "boltz2_functional_panel",
            "source_record_id": "CASE_T2B_005:VWF_D2449N:boltz2-functional-panel",
            "query": "D2449N", "conclusion": "D2449N boltz",
        },
    ]).to_csv(returned, index=False)
    monkeypatch.setenv("VWF_COMPUTATIONAL_EVIDENCE", str(returned))
    provider = LocalComputationalPanelProvider(ROOT)
    first = VariantContext(
        source_row_id="CASE_T2B_005_VARIANT_1", variant_index=1, gene="VWF",
        hgvs_p="p.Ala1461Asp", hg38_chromosome="chr12", hg38_position=6019036,
        hg38_ref="G", hg38_alt="T", alphagenome_request_status="READY", boltz_request_status="READY",
    )
    second = VariantContext(
        source_row_id="CASE_T2B_005_VARIANT_2_BENIGN", variant_index=2, gene="VWF",
        hgvs_p="p.Asp2449Asn", alphagenome_request_status="READY", boltz_request_status="READY",
    )
    first_items, _ = provider.collect(patient_id="CASE_T2B_005", variant=first)
    second_items, _ = provider.collect(patient_id="CASE_T2B_005", variant=second)
    assert [item.conclusion for item in first_items if item.source == "alphagenome_full_profile"] == ["A1461D alpha"]
    assert all(item.conclusion != "D2449N boltz" for item in first_items)
    assert [item.conclusion for item in second_items if item.source == "boltz2_functional_panel"] == ["D2449N boltz"]
    assert all(item.conclusion != "A1461D alpha" for item in second_items)


def test_md_status_distinguishes_not_targeted_from_missing_target() -> None:
    provider = LocalComputationalPanelProvider(ROOT)
    not_targeted = VariantContext(
        source_row_id="CASE_T1_001",
        variant_index=1,
        gene="VWF",
        hgvs_p="p.Ala1500Val",
        alphagenome_request_status="READY",
        boltz_request_status="READY",
    )
    items, completed_status = provider.collect(patient_id="CASE_T1_001", variant=not_targeted)
    assert completed_status["md"] == "returned_panel_embedded"
    md = next(item for item in items if item.source == "md_targeted_panel")
    assert [m["code"] for m in md.computational_payload["measurements"]] == [
        "md.p0_a2_folded_3gxb"
    ]
    comparison = md.computational_payload["measurements"][0]["matched_reference"]
    assert comparison["same_protocol_parameters"] is True
    assert comparison["same_initial_preparation"] is True

    targeted_without_return = VariantContext(
        source_row_id="CASE_TEST",
        variant_index=1,
        gene="VWF",
        hgvs_p="p.Pro1413Leu",
        alphagenome_request_status="READY",
        boltz_request_status="READY",
    )
    _, targeted_status = provider.collect(patient_id="CASE_TEST", variant=targeted_without_return)
    assert targeted_status["md"] == "targeted_result_missing"


def test_r1205h_retry_preparation_is_exposed_as_a_comparison_limit() -> None:
    provider = LocalComputationalPanelProvider(ROOT)
    variant = VariantContext(
        source_row_id="CASE_T1_009",
        variant_index=1,
        gene="VWF",
        hgvs_p="p.Arg1205His",
        alphagenome_request_status="READY",
        boltz_request_status="READY",
    )
    items, status = provider.collect(patient_id="CASE_T1_009", variant=variant)
    assert status["md"] == "returned_panel_embedded"
    md = next(item for item in items if item.source == "md_targeted_panel")
    measurement = md.computational_payload["measurements"][0]
    assert measurement["code"] == "md.p0_dprime_d3_6n29"
    assert measurement["matched_reference"]["same_protocol_parameters"] is True
    assert measurement["matched_reference"]["same_initial_preparation"] is False
    assert "down-weighted" in measurement["official_or_pipeline_semantics"]


def test_p0_inventory_does_not_claim_missing_v1316m_or_p1413l_trajectories() -> None:
    inventory = pd.read_csv(
        ROOT / "outputs/computational_evidence_16case_20260905/model_protocol_inventory.csv"
    )
    rows = inventory[
        inventory["case_id"].isin(["CASE_T1_008", "CASE_T2B_001", "CASE_T2B_002"])
        & inventory["protocol_id"].eq("md_20ns_p0__a1_gpiba_1SQ0")
    ]
    assert len(rows) == 3
    assert set(rows["status"]) == {"not_run_out_of_scope"}
    assert not rows["eligible_for_agent"].astype(bool).any()


def test_p0_summary_passes_basic_geometry_and_pairing_qc() -> None:
    summary = pd.read_csv(
        ROOT
        / "outputs/computational_panel_20260829/md/p0_experimental_20ns"
        / "p0_paired_md_summary.csv"
    )
    assert set(summary["variant"]) == {
        "R1308C", "S1310F", "R1341W", "A1461D", "A1500V", "R1205H"
    }
    assert summary["duration_ns"].eq(20.0).all()
    assert summary["wt_duration_ns"].eq(20.0).all()
    # A box-crossing artifact previously inflated these values to ~3-4 nm.
    assert summary["variant_chain_backbone_rmsd_tail_mean_nm"].lt(1.2).all()
    assert summary["wt_variant_chain_backbone_rmsd_tail_mean_nm"].lt(1.2).all()
    r1205h = summary[summary["variant"].eq("R1205H")].iloc[0]
    assert bool(r1205h["same_initial_preparation"]) is False
