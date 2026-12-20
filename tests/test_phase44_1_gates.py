"""Regression tests for Phase 4.4.1 schema normalization and extraction gates."""

from __future__ import annotations

import json

import pytest
from pydantic import ValidationError

from vwf_agent.llm_extractor import (
    PP4_DUAL_GENE_UNCONFIRMED_PHASE,
    PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED,
    PS3_MISSING_EXPERIMENTAL_CONTROLS,
    PS3_PS4_PP4_SAME_QUOTE_CONFLICT,
    PS4_NORMAL_PHENOTYPE_CONFLICT,
    ExtractionBundle,
    prepare_bundle_for_06a,
)
from vwf_agent.orchestrator import _append_audit_review_entries
from vwf_agent.schemas import EvidenceItem, LabMeasurement

ALLELE = "NM_000552.5:c.4079T>C"
PMID = "90000001"
LOCATOR = "PMC90000001 | sec:Results | p#1"


def _item(code: str, quote: str, **updates) -> EvidenceItem:
    defaults = {
        "evidence_id": f"{code}-1",
        "allele_key": ALLELE,
        "category": "FUNCTIONAL" if code == "PS3" else "CASE_SEGREGATION",
        "code": code,
        "direction": "PATHOGENIC",
        "strength": "SUPPORTING",
        "dedup_entity_key": f"{code}:{PMID}",
        "source_type": "ORIGINAL_PAPER",
        "source_pmid": PMID,
        "source_locator": LOCATOR,
        "verbatim_quote": quote,
    }
    defaults.update(updates)
    return EvidenceItem(**defaults)


def _prepare(items: list[EvidenceItem]):
    quote_text = " ".join(item.verbatim_quote or "" for item in items)
    bundle = ExtractionBundle(source_pmid=PMID, evidence_items=items, cases=[])
    return prepare_bundle_for_06a(
        bundle, pmcid="PMC90000001", disease_subtype="VWD_1", passage_text=quote_text
    )


@pytest.mark.parametrize(
    "source_name",
    ["VWF:Ac", "VWF:Act", "VWF:RCo/VWF:Ag", "VWF:CB/VWF:Ag", "VWF:Act/VWF:Ag", "VWF:Ac / VWF:Ag"],
)
def test_known_assay_aliases_and_ratios_preserve_source_name(source_name: str) -> None:
    lab = LabMeasurement.model_validate({"assay_name": source_name, "value": 0.42, "status": "OBSERVED"})
    assert lab.assay_name == "OTHER"
    assert lab.assay_name_raw == source_name
    assert lab.method == f"Source assay label: {source_name}"


def test_unknown_assay_name_is_not_silently_accepted() -> None:
    with pytest.raises(ValidationError):
        LabMeasurement.model_validate({"assay_name": "arbitrary assay"})


def test_ps4_normal_phenotype_is_held_and_logged(tmp_path) -> None:
    quote = "Three independent probands carrying c.4079T>C had a normal laboratory phenotype."
    item = _item("PS4", quote)
    _, scoreable, held = _prepare([item])
    assert scoreable == []
    assert held[0].exclusion_reason == PS4_NORMAL_PHENOTYPE_CONFLICT
    path = tmp_path / "review_conflict_log.json"
    _append_audit_review_entries(
        path, receipts=[], quarantined=[], verification_warnings=[], held_evidence=[(ALLELE, held[0])]
    )
    assert PS4_NORMAL_PHENOTYPE_CONFLICT in json.loads(path.read_text())[0]["conflict_categories"]


@pytest.mark.parametrize(
    ("quote", "controls", "granularity", "reason"),
    [
        (
            "The VWF:Act/VWF:Ag ratio and normal multimers were observed in the patient.",
            True,
            "CASE_LEVEL",
            PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED,
        ),
        (
            "In silico analysis predicted loss of VWF binding.",
            True,
            "CASE_LEVEL",
            PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED,
        ),
        (
            "In vitro recombinant VWF binding assay showed reduced binding versus wild-type control.",
            None,
            "CASE_LEVEL",
            PS3_MISSING_EXPERIMENTAL_CONTROLS,
        ),
        (
            "In vitro recombinant VWF binding assay showed reduced binding versus wild-type control.",
            True,
            "VARIANT_SUMMARY",
            "PS3_VARIANT_SUMMARY_NOT_ADMISSIBLE",
        ),
    ],
)
def test_ps3_requires_experimental_validation_and_adequate_controls(
    quote: str, controls: bool | None, granularity: str, reason: str
) -> None:
    item = _item(
        "PS3", quote, category="FUNCTIONAL", functional_controls_adequate=controls, granularity=granularity
    )
    _, scoreable, held = _prepare([item])
    assert scoreable == []
    assert held[0].exclusion_reason == reason


def test_ps3_allows_controlled_in_vitro_functional_validation() -> None:
    quote = "In vitro recombinant VWF binding assay showed reduced binding versus wild-type control."
    item = _item("PS3", quote, category="FUNCTIONAL", functional_controls_adequate=True)
    _, scoreable, held = _prepare([item])
    assert len(scoreable) == 1 and scoreable[0].code == "PS3"
    assert held == []


def test_ps3_requires_explicit_experimental_control_in_quote_even_if_flag_is_true() -> None:
    quote = "In vitro recombinant VWF binding assay showed reduced binding."
    item = _item(
        "PS3", quote, category="FUNCTIONAL", functional_controls_adequate=True
    )
    _, scoreable, held = _prepare([item])
    assert scoreable == []
    assert held[0].exclusion_reason == PS3_MISSING_EXPERIMENTAL_CONTROLS


def test_same_source_quote_cannot_admit_ps3_and_pp4_together() -> None:
    quote = "In vitro recombinant VWF binding assay showed reduced binding versus wild-type control."
    ps3 = _item("PS3", quote, category="FUNCTIONAL", functional_controls_adequate=True)
    pp4 = _item("PP4", quote, category="OTHER", evidence_id="PP4-1")
    _, scoreable, held = _prepare([ps3, pp4])
    assert scoreable == []
    assert {item.code for item in held} == {"PS3", "PP4"}
    assert all(item.exclusion_reason == PS3_PS4_PP4_SAME_QUOTE_CONFLICT for item in held)


def test_same_source_quote_gate_applies_when_other_codes_are_also_present() -> None:
    quote = "In vitro recombinant VWF binding assay showed reduced binding versus wild-type control."
    ps3 = _item("PS3", quote, category="FUNCTIONAL", functional_controls_adequate=True)
    pp4 = _item("PP4", quote, category="OTHER", evidence_id="PP4-1")
    bs4 = _item("BS4", quote, category="CASE_SEGREGATION", evidence_id="BS4-1")
    _, scoreable, held = _prepare([ps3, pp4, bs4])
    assert [item.code for item in scoreable] == ["BS4"]
    assert {item.code for item in held} == {"PS3", "PP4"}


def test_same_source_quote_uses_bundle_pmid_when_item_pmid_is_missing() -> None:
    quote = "In vitro recombinant VWF binding assay showed reduced binding versus wild-type control."
    ps3 = _item("PS3", quote, category="FUNCTIONAL", functional_controls_adequate=True, source_pmid=None)
    pp4 = _item("PP4", quote, category="OTHER", evidence_id="PP4-1", source_pmid=None)
    _, scoreable, held = _prepare([ps3, pp4])
    assert scoreable == []
    assert {item.code for item in held} == {"PS3", "PP4"}
    assert all(item.exclusion_reason == PS3_PS4_PP4_SAME_QUOTE_CONFLICT for item in held)


def test_unconfirmed_dual_gene_pp4_is_held_and_logged(tmp_path) -> None:
    quote = "VWF c.4079T>C and F5 c.1601G>A were listed with phase unconfirmed."
    item = _item("PP4", quote, phase_status="UNCONFIRMED", category="OTHER")
    _, scoreable, held = _prepare([item])
    assert scoreable == []
    assert held[0].exclusion_reason == PP4_DUAL_GENE_UNCONFIRMED_PHASE
    path = tmp_path / "review_conflict_log.json"
    _append_audit_review_entries(
        path, receipts=[], quarantined=[], verification_warnings=[], held_evidence=[(ALLELE, held[0])]
    )
    assert PP4_DUAL_GENE_UNCONFIRMED_PHASE in json.loads(path.read_text())[0]["conflict_categories"]
