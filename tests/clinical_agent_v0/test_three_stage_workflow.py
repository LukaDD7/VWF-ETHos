from __future__ import annotations

import json
from pathlib import Path
import sys

import pytest
from pydantic import ValidationError


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.vwd_clinical_agent.graph import build_workflow
from src.vwd_clinical_agent.azure import DeterministicLLMProvider
from src.vwd_clinical_agent.acquisition import AgenticEvidenceAcquirer, summarize_fhir_bundle
from src.vwd_clinical_agent.evidence_quality import check_evidence_contract
from src.vwd_clinical_agent.schemas import MechanismReasoningOutput, RecommendedNextStep
from src.vwd_clinical_agent.tools.base import ToolRequest, ToolResponse
from src.vwd_clinical_agent.tools.fhir import FHIRBundle, FHIRResource
from src.vwd_clinical_agent.tools.guideline_reference import interpretation_reference_bundle
from src.vwd_clinical_agent.tools.matrix import EvidenceToolMatrix
from src.vwd_clinical_agent.tools.online import PubMedSearchProvider
from src.vwd_clinical_agent.workbook import LocalWorkbookProvider, mask_evaluation_text
from src.vwd_clinical_agent.workflow_v1 import _normalize_reference_aliases, _validate_reasoning_references


TYPE1_WORKBOOK = ROOT / "outputs/type1_panel_agent_20260828/type1_panel_agent_package.xlsx"
TYPE2B_WORKBOOK = ROOT / "outputs/type2b_panel_agent_20260829/type2b_panel_agent_package.xlsx"


def test_deterministic_stage3_satisfies_current_computational_contract() -> None:
    clinical = {
        "resource_id": "Observation/clinical",
        "type": "Observation",
        "name": "Clinical observation",
    }
    alphagenome = {
        "resource_id": "Observation/alphagenome",
        "name": "alphagenome computational result",
        "measurements": [
            {
                "code": "alphagenome.paired_rna_seq",
                "output_type": "RNA_SEQ",
                "status": "available",
                "official_output_definition": {"units": "normalized read signal"},
                "track_pairs": [
                    {
                        "ref_at_peak": 1.0,
                        "alt_at_peak": 1.1,
                        "delta_at_peak": 0.1,
                        "track_metadata": {"name": "endothelial RNA track"},
                    }
                ],
            },
            {
                "code": "alphagenome.rna_seq",
                "modality": "RNA_SEQ",
                "status": "available",
                "case_value": {"absolute_max": 0.1},
            },
        ],
    }
    md = {
        "resource_id": "Observation/md",
        "name": "md computational result",
        "measurements": [
            {
                "code": "md.test_layer",
                "status": "available",
                "case_value": {"tail_mean": 2.0},
                "matched_reference": {"values": {"tail_mean": 1.5}},
                "derived_case_minus_matched_reference": {"values": {"tail_mean": 0.5}},
                "official_or_pipeline_semantics": "A descriptive trajectory metric.",
            }
        ],
    }
    payload = {
        "stage": "mechanism_reasoning_and_report",
        "fhir_evidence": [clinical],
        "computational_evidence": [alphagenome, md],
    }
    raw = DeterministicLLMProvider().complete_json("unused", json.dumps(payload))
    result = MechanismReasoningOutput.model_validate(raw)
    evidence = [clinical, alphagenome, md]
    _validate_reasoning_references(result, evidence)

    assert result.abstention is True
    assert {item.evidence_ref for item in result.computational_assessments} == {
        "Observation/alphagenome",
        "Observation/md",
    }
    assert {(item.evidence_ref, item.measurement_code) for item in result.md_layer_assessments} == {
        ("Observation/md", "md.test_layer")
    }
    assert result.modality_assessments[0].paired_measurement_disposition == "not_selected_scope_not_relevant"
    alpha_assessment = next(
        item for item in result.computational_assessments if item.evidence_ref == "Observation/alphagenome"
    )
    assert "nor directly comparable across modalities" in alpha_assessment.mechanism_interpretation
    assert "## Computational mechanism" in result.report_markdown
    assert "### Observed data" in result.report_markdown
    assert "### Mechanistic interpretation" in result.report_markdown
    assert "### Evidence boundary" in result.report_markdown
    observed_block, interpretation_block = result.report_markdown.split(
        "### Mechanistic interpretation", 1
    )
    assert "case tail_mean=2" in observed_block
    assert "case tail_mean=2" not in interpretation_block
    assert check_evidence_contract(result, evidence) == []


def test_protocol_mechanism_direction_is_preserved_in_final_report() -> None:
    mechanism = {
        "resource_id": "Observation/mechanism-result-contract",
        "type": "Observation",
        "name": "Protocol-conformant VWD computational result for mechanism assessment",
        "code": {
            "coding": [
                {
                    "system": "https://vwf-ethos.org/fhir/CodeSystem/computational-mechanism",
                    "code": "M6_2B_A1_GOF",
                }
            ]
        },
        "measurements": [
            {
                "code": "AIM_A1_CONTACT_OCCUPANCY",
                "status": "available",
                "case_value": 0.7,
                "reference_value": 0.4,
                "delta_case_minus_reference": 0.3,
            }
        ],
        "notes": [
            {
                "qc": {"passed": True, "failures": []},
                "mechanism_assessment": {
                    "supports": ["M6_2B_A1_GOF"],
                    "contradicts": [],
                    "indeterminate": [],
                    "confidence": "moderate",
                    "reasons": ["Predeclared protocol measurements met the support rule."],
                },
                "limitations": ["Research-only computational surrogate."],
            }
        ],
    }
    raw = DeterministicLLMProvider().complete_json(
        "unused",
        json.dumps(
            {
                "stage": "mechanism_reasoning_and_report",
                "fhir_evidence": [],
                "computational_evidence": [mechanism],
            }
        ),
    )
    result = MechanismReasoningOutput.model_validate(raw)
    assessment = result.computational_assessments[0]
    assert assessment.signal_assessment == "supports"
    assert "M6_2B_A1_GOF" in assessment.affected_mechanisms
    _validate_reasoning_references(result, [mechanism])

    inconsistent = result.model_copy(deep=True)
    inconsistent.computational_assessments[0].signal_assessment = "contradicts"
    with pytest.raises(ValueError, match="direction conflicts"):
        _validate_reasoning_references(inconsistent, [mechanism])


def test_deterministic_acquisition_queue_can_satisfy_pubmed_refinement_gate() -> None:
    cases, _ = LocalWorkbookProvider(TYPE1_WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_T1_001")
    queue = AgenticEvidenceAcquirer._deterministic_queue(case.variants[0])
    searches = [
        item["arguments"]["query"]
        for item in queue
        if item.get("tool") == "pubmed_eutils"
    ]

    assert len(searches) == 3
    assert len(set(searches)) == 3


def test_all_16_evaluation_cases_are_label_masked_for_agents() -> None:
    cases = []
    for workbook in (TYPE1_WORKBOOK, TYPE2B_WORKBOOK):
        loaded, audit = LocalWorkbookProvider(workbook).load_cases()
        assert audit["evaluation_labels_masked"] is True
        cases.extend(loaded)
    assert len(cases) == 16
    forbidden = [
        "CASE_T1_",
        "CASE_T2B_",
        "reported_acmg",
        "interpretation_constraints",
        "Likely Pathogenic",
        "LikelyPathogenic",
        "benign_reported",
        "_BENIGN",
        "低血小板计数与低浓度RIPA是2B轴重要证据",
        "type2b_panel_agent",
        "type1_panel_agent",
    ]
    for case in cases:
        serialized = case.model_dump_json()
        assert case.patient_id.startswith("EVAL-")
        assert not any(token in serialized for token in forbidden)


def test_real_low_dose_ripa_value_is_preserved_but_author_hint_is_removed() -> None:
    cases, _ = LocalWorkbookProvider(TYPE2B_WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_T2B_001")
    assert case.clinical_context.low_dose_ristocetin.observed is True
    assert case.clinical_context.low_dose_ristocetin.value == 0.569
    assert case.clinical_context.low_dose_ristocetin.unit is None
    assert case.clinical_context.low_dose_ristocetin.reference_range is None
    assert case.clinical_context.interpretation_constraints == []
    assert "2B" not in (case.clinical_context.symptoms or "")


def test_explicit_subtype_in_free_text_is_masked() -> None:
    cases, _ = LocalWorkbookProvider(TYPE2B_WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_T2B_006")
    assert "2B" not in (case.clinical_context.symptoms or "")
    assert "MASKED_EVALUATION_LABEL" in (case.clinical_context.symptoms or "")


@pytest.mark.parametrize(
    "text",
    [
        "type 2B VWD",
        "type 2B von Willebrand disease",
        "考虑2B VWD",
        "VWD 2B",
        "VWD-2B",
        "2B亚型VWD",
        "von Willebrand disease 2B",
        "Type IIb VWD",
        "VWD Type IIb",
        "诊断为ⅡB型血管性血友病",
        "2B轴重要证据",
    ],
)
def test_common_retrospective_subtype_spellings_are_masked(text: str) -> None:
    masked = mask_evaluation_text(text)

    assert masked is not None
    assert "[MASKED_EVALUATION_LABEL]" in masked
    assert "2B" not in masked.upper()
    assert "ⅡB" not in masked.upper()


@pytest.mark.parametrize(
    "text",
    [
        "Known type 1 diabetes mellitus",
        "Possible type II collagen disorder",
        "考虑1型糖尿病",
        "诊断为3型高脂蛋白血症",
    ],
)
def test_non_vwd_type_labels_are_not_overmasked(text: str) -> None:
    assert mask_evaluation_text(text) == text


def test_acquisition_agent_selects_and_executes_fhir_tool_then_reasons() -> None:
    class ScriptedAgent:
        name = "scripted_agent"
        version = "test"
        deployment = "test"

        def __init__(self) -> None:
            self.acquisition_turn = 0

        def complete_json(self, system_prompt: str, user_prompt: str) -> dict:
            if "evidence-acquisition agent" in system_prompt:
                self.acquisition_turn += 1
                if self.acquisition_turn == 1:
                    return {
                        "action": "call_tool",
                        "tool": "fhir_evidence_store",
                        "operation": "search_evidence",
                        "arguments": {"category": "guideline", "query": ""},
                        "rationale": "Inspect the supplied guideline before interpreting the case.",
                    }
                return {
                    "action": "finish",
                    "tool": None,
                    "operation": None,
                    "arguments": {},
                    "rationale": "The bounded test acquisition is complete.",
                }
            payload = json.loads(user_prompt)
            guideline_ref = next(
                item["resource_id"]
                for item in payload["fhir_evidence"]
                if item["type"] == "DocumentReference"
            )
            clinical_ref = next(
                item["resource_id"]
                for item in payload["fhir_evidence"]
                if item["type"] == "Observation"
            )
            return {
                "report_markdown": f"Observed clinical data are available [{clinical_ref}].",
                "subtype_assessments": [
                    {
                        "subtype": "unresolved",
                        "confidence": "low",
                        "interpretation": "This bounded unit test does not acquire variant-specific evidence.",
                        "evidence_refs": [clinical_ref, guideline_ref],
                        "counterevidence_refs": [],
                    }
                ],
                "computational_assessments": [],
                "overall_confidence": "low",
                "abstention": False,
                "expert_review_required": True,
                "supporting_evidence_refs": [clinical_ref, guideline_ref],
                "contradicting_evidence_refs": [],
                "missing_information": ["variant-specific evidence"],
                "recommended_next_steps": [],
            }

    cases, _ = LocalWorkbookProvider(TYPE1_WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_T1_001")
    provider = ScriptedAgent()
    result = build_workflow(provider, EvidenceToolMatrix()).invoke(
        {
            "run_id": "three-stage-test",
            "case": case,
            "mode": "retrospective",
            "trace": [],
            "provider_calls": [],
        }
    )
    assert [event.node for event in result["trace"]] == [
        "prepare_input",
        "propose_mechanism_hypotheses",
        "acquire_evidence",
        "reassess_mechanism_hypotheses",
        "plan_mechanism_compute",
        "skip_mechanism_compute",
        "update_mechanism_hypotheses",
        "integrate_reasoning_and_report",
    ]
    tool_events = [event for event in result["acquisition_agent_log"] if event.get("tool")]
    assert [event["tool"] for event in tool_events] == ["fhir_evidence_store"]
    assert tool_events[0]["tool_status"] == "success"
    assert result["reasoning_agent_audit"]["fallback_used"] is False
    assert result["final_opinion"].abstention is False


def test_final_reasoning_rejects_string_boolean() -> None:
    class WrongTypes:
        name = "wrong_types"
        version = "test"

        def complete_json(self, system_prompt: str, user_prompt: str) -> dict:
            return {
                "report_markdown": "unsupported",
                "subtype_assessments": [],
                "computational_assessments": [],
                "overall_confidence": "low",
                "abstention": "false",
                "expert_review_required": True,
                "supporting_evidence_refs": [],
                "contradicting_evidence_refs": [],
                "missing_information": [],
                "recommended_next_steps": [],
            }

    cases, _ = LocalWorkbookProvider(TYPE1_WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_T1_001")
    result = build_workflow(WrongTypes()).invoke(
        {"run_id": "strict-bool-test", "case": case, "trace": [], "provider_calls": []}
    )
    assert result["reasoning_agent_audit"]["fallback_used"] is True
    assert result["final_opinion"].abstention is True
    assert any(flag.code == "llm_json_fallback" for flag in result["safety_flags"])


def test_repeated_completed_source_does_not_mark_acquisition_complete() -> None:
    class RepeatingAgent:
        name = "repeating_agent"
        version = "test"

        def complete_json(self, system_prompt: str, user_prompt: str) -> dict:
            return {
                "action": "call_tool",
                "tool": "fhir_evidence_store",
                "operation": "search_evidence",
                "arguments": {"category": "guideline", "query": ""},
                "rationale": "Repeat the same completed collection.",
            }

    cases, _ = LocalWorkbookProvider(TYPE1_WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_T1_001")
    bundle = interpretation_reference_bundle(case.patient_id)
    acquirer = AgenticEvidenceAcquirer(
        llm_provider=RepeatingAgent(),
        matrix=EvidenceToolMatrix(),
        max_rounds_per_variant=3,
    )
    _, audit, _, _, complete = acquirer.acquire(case=case, bundle=bundle)
    calls = [event for event in audit if event.get("tool")]
    assert calls[0]["tool_status"] == "success"
    assert calls[1]["redundant_call_rejected"] is True
    assert calls[2]["redundant_call_rejected"] is True
    assert complete is False
    assert audit[-1]["termination"] == "round_limit_or_invalid_decision"


def test_clingen_call_is_rejected_until_ensembl_supplies_hgvsg(monkeypatch) -> None:
    class PrematureClinGenAgent:
        name = "premature_clingen_agent"
        version = "test"

        def __init__(self) -> None:
            self.turn = 0

        def complete_json(self, system_prompt: str, user_prompt: str) -> dict:
            self.turn += 1
            if self.turn in {1, 3}:
                return {
                    "action": "call_tool",
                    "tool": "clingen_erepo",
                    "operation": "expert_classification",
                    "arguments": {"hgvs_c": "c.3946G>A", "hgvsg": None},
                    "rationale": "Retrieve the expert assertion.",
                }
            if self.turn == 2:
                return {
                    "action": "call_tool",
                    "tool": "ensembl_variant_recoder",
                    "operation": "normalize_variant",
                    "arguments": {"hgvs_c": "c.3946G>A"},
                    "rationale": "Normalize before identifier-dependent tools.",
                }
            return {"action": "finish", "tool": None, "operation": None, "arguments": {}, "rationale": "Done."}

    normalized = FHIRResource(
        resourceType="Observation",
        id="normalized-test",
        status="final",
        code={"text": "Normalized VWF variant"},
        component=[
            {"code": {"text": "hgvsg"}, "valueString": "NC_000012.12:g.6019472C>T"},
            {"code": {"text": "rsid"}, "valueString": "rs61749397"},
            {"code": {"text": "chrom-pos-ref-alt"}, "valueString": "chr12-6019472-C-T"},
        ],
    )
    invoked: list[tuple[str, dict]] = []

    def fake_invoke(tool: str, request: ToolRequest) -> ToolResponse:
        invoked.append((tool, request.parameters))
        output = FHIRBundle.of([normalized]) if tool == "ensembl_variant_recoder" else FHIRBundle(type="collection")
        return ToolResponse(tool=tool, operation=request.operation, status="success", output=output)

    cases, _ = LocalWorkbookProvider(TYPE2B_WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_T2B_001")
    matrix = EvidenceToolMatrix()
    monkeypatch.setattr(matrix.registry, "invoke", fake_invoke)
    acquirer = AgenticEvidenceAcquirer(
        llm_provider=PrematureClinGenAgent(), matrix=matrix, max_rounds_per_variant=4
    )
    _, audit, _, _, complete = acquirer.acquire(case=case, bundle=FHIRBundle(type="collection"))

    clingen_events = [event for event in audit if event.get("tool") == "clingen_erepo"]
    assert clingen_events[0]["tool_status"] == "rejected"
    assert clingen_events[0]["prerequisite_rejected"] is True
    assert clingen_events[1]["tool_status"] == "success"
    assert [tool for tool, _ in invoked] == ["ensembl_variant_recoder", "clingen_erepo"]
    assert invoked[-1][1]["hgvsg"] == "NC_000012.12:g.6019472C>T"
    assert complete is True


def test_pubmed_summary_exposes_abstract_and_full_text_availability_not_raw_full_text() -> None:
    document = FHIRResource(
        resourceType="DocumentReference",
        id="pubmed-test",
        status="current",
        description="A relevant paper",
        extension=[
            {"url": "https://example/pub-abstract", "valueString": "Mechanistic abstract."},
            {"url": "https://example/pub-full-text", "valueString": "SECRET FULL TEXT"},
            {"url": "https://example/pub-variant-specific", "valueBoolean": True},
        ],
    )
    summary = summarize_fhir_bundle(FHIRBundle.of([document]))[0]
    assert summary["metadata"]["pub-abstract"] == "Mechanistic abstract."
    assert summary["metadata"]["pub-full-text-available"] is True
    assert summary["metadata"]["pub-full-text-char-count"] == len("SECRET FULL TEXT")
    assert "SECRET FULL TEXT" not in json.dumps(summary)


def test_computational_measurements_are_decoded_without_truncation() -> None:
    measurement = {"case_value": {"signed_min": -0.001, "signed_max": 0.002}, "official_semantics": "x" * 3000}
    resource = FHIRResource(
        resourceType="Observation", id="computed-test", status="final",
        component=[{
            "code": {"text": "alphagenome.rna_seq", "coding": [{
                "system": "https://vwf-ethos.org/CodeSystem/computational-measurement",
                "code": "alphagenome.rna_seq",
            }]},
            "valueString": json.dumps(measurement),
        }],
    )
    summary = summarize_fhir_bundle(FHIRBundle.of([resource]), max_text=100)[0]
    assert summary["measurements"] == [{"code": "alphagenome.rna_seq", **measurement}]
    assert summary["components"] == []


def test_required_source_coverage_counts_terminal_calls_but_not_policy_rejections() -> None:
    from src.vwd_clinical_agent.azure import DeterministicLLMProvider

    acquirer = AgenticEvidenceAcquirer(
        llm_provider=DeterministicLLMProvider(), matrix=EvidenceToolMatrix(),
        required_tools={"clingen_erepo", "open_cravat"},
    )
    audit = [
        {"tool": "clingen_erepo", "tool_status": "rejected", "prerequisite_rejected": True},
        {"tool": "open_cravat", "tool_status": "not_found"},
    ]
    assert acquirer._missing_coverage(FHIRBundle(), set(), audit) == ["uninspected_source:clingen_erepo"]


def test_reasoning_contract_gets_one_bounded_citation_repair() -> None:
    class CitationRepairAgent:
        name = "citation_repair_agent"
        version = "test"
        deployment = "test"

        def __init__(self) -> None:
            self.turn = 0

        def complete_json(self, system_prompt: str, user_prompt: str) -> dict:
            self.turn += 1
            if "strict JSON-contract repair" in system_prompt:
                payload = json.loads(user_prompt)
                clinical_ref = next(
                    ref for ref in payload["allowed_fhir_references"] if ref.startswith("Observation/")
                )
            else:
                clinical_ref = "Observation/mistyped-reference"
            return {
                "report_markdown": f"A clinical observation was reviewed [{clinical_ref}].",
                "subtype_assessments": [
                    {
                        "subtype": "unresolved",
                        "confidence": "low",
                        "interpretation": "Evidence is insufficient for a specific mechanism.",
                        "evidence_refs": [clinical_ref],
                        "counterevidence_refs": [],
                    }
                ],
                "computational_assessments": [],
                "overall_confidence": "low",
                "abstention": False,
                "expert_review_required": True,
                "supporting_evidence_refs": [clinical_ref],
                "contradicting_evidence_refs": [],
                "missing_information": [],
                "recommended_next_steps": [],
            }

    cases, _ = LocalWorkbookProvider(TYPE1_WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_T1_001")
    result = build_workflow(CitationRepairAgent()).invoke(
        {"run_id": "citation-repair-test", "case": case, "trace": [], "provider_calls": []}
    )
    assert result["reasoning_agent_audit"]["repair_used"] is True
    assert result["reasoning_agent_audit"]["fallback_used"] is False
    assert result["reasoning_agent_audit"]["validation_error"] is None
    assert any(call["stage"] == "reasoning_contract_repair" for call in result["provider_calls"])


def test_reasoning_repair_receives_every_multi_variant_computational_resource(monkeypatch) -> None:
    from src.vwd_clinical_agent import evidence_quality, workflow_v1

    clinical_ref = "Observation/clinical"
    computational_refs = [
        "Observation/computational-result-variant-1",
        "Observation/computational-result-variant-2",
    ]
    evidence = [
        {"resource_id": clinical_ref, "type": "Observation", "name": "clinical"},
        {
            "resource_id": computational_refs[0],
            "type": "Observation",
            "name": "boltz computational result",
            "measurements": [{"code": "boltz2.variant_1", "case_value": 0.7}],
        },
        {
            "resource_id": computational_refs[1],
            "type": "Observation",
            "name": "boltz computational result",
            "measurements": [{"code": "boltz2.variant_2", "case_value": 0.8}],
        },
    ]
    monkeypatch.setattr(workflow_v1, "_reasoning_evidence", lambda state: evidence)
    monkeypatch.setattr(evidence_quality, "check_evidence_contract", lambda result, supplied: [])

    def assessment(ref: str) -> dict:
        return {
            "source_name": "boltz",
            "evidence_ref": ref,
            "signal_assessment": "context_only",
            "observed_result": "A supplied model-confidence result was reviewed.",
            "reference_comparison": "No functional direction was assigned.",
            "mechanism_interpretation": "Structural model context only.",
            "affected_mechanisms": [],
            "alternative_explanations": [],
            "confidence": "low",
        }

    def report(refs: list[str]) -> dict:
        return {
            "report_markdown": f"A clinical observation was reviewed [{clinical_ref}].",
            "subtype_assessments": [],
            "computational_assessments": [assessment(ref) for ref in refs],
            "overall_confidence": "low",
            "abstention": False,
            "expert_review_required": True,
            "supporting_evidence_refs": [clinical_ref],
            "contradicting_evidence_refs": [],
            "missing_information": [],
            "recommended_next_steps": [],
        }

    class MultiVariantRepairAgent:
        name = "multi_variant_repair_agent"
        version = "test"
        deployment = "test"

        def complete_json(self, system_prompt: str, user_prompt: str) -> dict:
            if "strict JSON-contract repair" not in system_prompt:
                return report(computational_refs[:1])
            payload = json.loads(user_prompt)
            assert payload["required_computational_references"] == computational_refs
            assert [
                item["resource_id"] for item in payload["required_computational_evidence"]
            ] == computational_refs
            assert payload["required_computational_evidence"][1]["measurements"] == [
                {"code": "boltz2.variant_2", "case_value": 0.8}
            ]
            assert "case_vs_matched_wt" not in payload["field_semantics"][
                "modality_assessments.comparison_scope"
            ]
            return report(payload["required_computational_references"])

    cases, _ = LocalWorkbookProvider(TYPE2B_WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_T2B_005")
    result = workflow_v1.reasoning_and_report_stage({"case": case}, MultiVariantRepairAgent())
    assert result["reasoning_agent_audit"]["repair_used"] is True
    assert result["reasoning_agent_audit"]["fallback_used"] is False
    assert [
        item.evidence_ref for item in result["final_opinion"].computational_assessments
    ] == computational_refs


def test_pubmed_provider_executes_one_semantic_query_without_hidden_broadening(monkeypatch) -> None:
    provider = PubMedSearchProvider()
    seen_queries: list[str] = []

    def fake_esearch(query: str, retmax: int) -> list[str]:
        seen_queries.append(query)
        return ["29925524"]

    monkeypatch.setattr(provider, "_esearch", fake_esearch)
    monkeypatch.setattr(
        provider,
        "_efetch",
        lambda ids: [
            {
                "pmid": ids[0],
                "title": "Protein kinase C signaling in VWD p.V1316M platelets",
                "journal": "Blood Advances",
                "year": "2018",
                "abstract": "The V1316M variant alters platelet signaling.",
                "doi": "example",
            }
        ],
    )
    query = '("V1316M"[Title/Abstract]) AND (VWF[Title/Abstract])'
    resources, status = provider.run(
        ToolRequest(
            operation="literature_search",
            patient_id="EVAL-TEST",
            variant_id="VAR-1",
            parameters={
                "query": query,
                "retmax": 5,
                "include_full_text": False,
                "hgvs_p": "p.Val1316Met",
                "variant_aliases": ["Val1316Met", "V1316M"],
            },
        )
    )
    assert status == "success"
    assert seen_queries == [query]
    document = next(resource for resource in resources if resource.resourceType == "DocumentReference")
    metadata = {extension["url"].rsplit("/", 1)[-1]: extension for extension in document.extension}
    assert metadata["pub-query-variant-specific-hit-count"]["valueInteger"] == 1


def test_agent_visible_pubmed_semantic_retries_are_capped_at_three(monkeypatch) -> None:
    class RefiningAgent:
        name = "refining_agent"
        version = "test"

        def __init__(self) -> None:
            self.turn = 0

        def complete_json(self, system_prompt: str, user_prompt: str) -> dict:
            self.turn += 1
            if self.turn <= 4:
                return {
                    "action": "call_tool",
                    "tool": "pubmed_eutils",
                    "operation": "literature_search",
                    "arguments": {"query": f"semantic-query-{self.turn}", "retmax": 5},
                    "rationale": "Refine the literature query.",
                }
            return {"action": "finish", "tool": None, "operation": None, "arguments": {}, "rationale": "Done."}

    cases, _ = LocalWorkbookProvider(TYPE1_WORKBOOK).load_cases()
    matrix = EvidenceToolMatrix()
    monkeypatch.setattr(
        matrix.registry,
        "invoke",
        lambda tool, request: ToolResponse(
            tool=tool,
            operation=request.operation,
            status="success",
            output=FHIRBundle(type="collection"),
        ),
    )
    acquirer = AgenticEvidenceAcquirer(
        llm_provider=RefiningAgent(), matrix=matrix, max_rounds_per_variant=5
    )
    _, audit, _, _, complete = acquirer.acquire(case=cases[0], bundle=FHIRBundle(type="collection"))
    calls = [event for event in audit if event.get("tool") == "pubmed_eutils"]
    assert [event["redundant_call_rejected"] for event in calls] == [False, False, False, True]
    assert "maximum of 3" in calls[-1]["tool_diagnostics"][0]
    assert complete is True


def test_computational_result_must_be_interpreted_exactly_once() -> None:
    result = MechanismReasoningOutput.model_validate(
        {
            "report_markdown": "No computational interpretation was supplied.",
            "subtype_assessments": [],
            "computational_assessments": [],
            "overall_confidence": "low",
            "abstention": True,
            "expert_review_required": True,
            "supporting_evidence_refs": [],
            "contradicting_evidence_refs": [],
            "missing_information": [],
            "recommended_next_steps": [],
        }
    )
    evidence = [
        {
            "resource_id": "Observation/computational-1",
            "type": "Observation",
            "name": "md computational result",
        }
    ]
    with pytest.raises(ValueError, match="coverage mismatch"):
        _validate_reasoning_references(result, evidence)


def test_terminal_report_contract_rejects_wait_actions() -> None:
    with pytest.raises(ValidationError):
        RecommendedNextStep.model_validate(
            {
                "action_code": "WAIT_SECOND_LEVEL_RESULTS",
                "priority": 1,
                "rationale": "Wait",
                "evidence_refs": [],
            }
        )


def test_uniquely_obvious_fhir_reference_typo_is_repaired_deterministically() -> None:
    evidence = [
        {
            "resource_id": "Observation/context-low-dose-ristocetin-platelet-aggregation",
            "type": "Observation",
            "name": "Low-dose ristocetin platelet aggregation",
        },
        {
            "resource_id": "Observation/context-high-dose-ristocetin-platelet-aggregation",
            "type": "Observation",
            "name": "High-dose ristocetin platelet aggregation",
        },
    ]
    normalized, repairs = _normalize_reference_aliases(
        {
            "report_markdown": "Value reviewed [Observation/context-low-dose-ristocetin-plate-aggregation].",
            "supporting_evidence_refs": ["Observation/context-low-dose-ristocetin-plate-aggregation"],
        },
        evidence,
    )
    expected = "Observation/context-low-dose-ristocetin-platelet-aggregation"
    assert normalized["supporting_evidence_refs"] == [expected]
    assert repairs == [
        {"from": "Observation/context-low-dose-ristocetin-plate-aggregation", "to": expected}
    ]
