from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys
from typing import Any

import pytest
from langgraph.checkpoint.memory import MemorySaver
from langgraph.types import Command
from pydantic import ValidationError


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.vwd_clinical_agent.schemas import (  # noqa: E402
    MechanismComputeDecision,
    MechanismHypothesisSet,
)
from src.vwd_clinical_agent.acquisition import AgenticEvidenceAcquirer  # noqa: E402
from src.vwd_clinical_agent.azure import DeterministicLLMProvider  # noqa: E402
from src.vwd_clinical_agent.graph import build_workflow  # noqa: E402
from src.vwd_clinical_agent.mechanism_planning import (  # noqa: E402
    JSONMechanismResultBank,
    compute_signature_for_request,
)
from src.vwd_clinical_agent.mechanistic_tasks import (  # noqa: E402
    MechanismAssessment,
    MechanismTaskResult,
    MechanismTaskStore,
    ProtocolRegistry,
    QCResult,
    TaskProposal,
    create_task_request,
    validate_task_result,
)
from src.vwd_clinical_agent.mechanistic_workflow import (  # noqa: E402
    build_mechanism_compute_workflow,
)
from src.vwd_clinical_agent.workflow_v1 import (  # noqa: E402
    _validate_hypothesis_revision_continuity,
    _validate_post_compute_direction,
)
from src.vwd_clinical_agent.workbook import LocalWorkbookProvider  # noqa: E402


REGISTRY_PATH = ROOT / "protocols/vwd_mechanistic_v1/registry.json"
TYPE2B_WORKBOOK = ROOT / "outputs/type2b_panel_agent_20260829/type2b_panel_agent_package.xlsx"


def _case(source_id: str = "CASE_T2B_001"):
    cases, _ = LocalWorkbookProvider(TYPE2B_WORKBOOK).load_cases()
    return next(item for item in cases if item.source_lookup_id == source_id)


def _completed_result(
    request: Any,
    registry: ProtocolRegistry,
    *,
    supports: list[str] | None = None,
    contradicts: list[str] | None = None,
) -> MechanismTaskResult:
    protocol = registry.protocols[request.acquisition.protocol_id]
    measurements = []
    for item in protocol.measurements:
        if item.comparison == "case_vs_matched_wt":
            case_value: Any = 2.0
            reference_value: Any = 1.0
            delta: Any = 1.0
        else:
            case_value = {"activated": 0.7}
            reference_value = {"activated": 0.2}
            delta = {"activated": 0.5}
        measurements.append(
            {
                "measurement_id": item.measurement_id,
                "definition_id": item.definition_id,
                "status": "available",
                "unit": registry.measurements[item.definition_id].default_unit,
                "case_value": case_value,
                "reference_value": reference_value,
                "delta_case_minus_reference": delta,
                "comparison_kind": item.comparison,
                "replicate_values": [case_value],
                "provenance": {"fixture": "contract-only"},
            }
        )
    selected = request.hypothesis.mechanism_id
    supports = [selected] if supports is None and contradicts is None else list(supports or [])
    contradicts = list(contradicts or [])
    return MechanismTaskResult(
        task_id=request.task_id,
        request_digest=request.request_digest,
        protocol_id=protocol.protocol_id,
        protocol_version=protocol.version,
        protocol_digest=protocol.digest,
        status="completed",
        completed_at="2026-09-15T00:00:00+00:00",
        software_versions={"fixture": "1.0"},
        runtime={"wall_seconds": 1},
        qc=QCResult(
            passed=True,
            failures=[],
            replicate_consistency=1.0,
            equilibration_passed=True,
            structure_integrity_passed=True,
            out_of_distribution=False,
        ),
        measurements=measurements,
        benchmark={
            "similarity_to_positive_controls": 0.8,
            "similarity_to_negative_controls": 0.2,
            "calibration_set_id": "contract-fixture",
            "out_of_distribution": False,
        },
        mechanism_assessment=MechanismAssessment(
            supports=supports,
            contradicts=contradicts,
            indeterminate=[],
            confidence="moderate",
            reasons=["Contract fixture for directional update validation."],
        ),
        limitations=["Contract fixture; not scientific evidence."],
    )


def _inconclusive_result(request: Any, registry: ProtocolRegistry) -> MechanismTaskResult:
    protocol = registry.protocols[request.acquisition.protocol_id]
    return MechanismTaskResult(
        task_id=request.task_id,
        request_digest=request.request_digest,
        protocol_id=protocol.protocol_id,
        protocol_version=protocol.version,
        protocol_digest=protocol.digest,
        status="inconclusive",
        completed_at="2026-09-15T00:00:00+00:00",
        software_versions={"fixture": "1.0"},
        runtime={"wall_seconds": 1},
        qc=QCResult(passed=False, failures=["insufficient sampling"]),
        measurements=[],
        benchmark={},
        mechanism_assessment=MechanismAssessment(
            supports=[],
            contradicts=[],
            indeterminate=[request.hypothesis.mechanism_id],
            confidence="low",
            reasons=["The predefined quality gate was not met."],
        ),
        limitations=["Insufficient sampling prevents directional interpretation."],
    )


def _result_bank(
    tmp_path: Path,
    proposal_payload: dict[str, Any],
    result_factory: Any = _completed_result,
) -> JSONMechanismResultBank:
    registry = ProtocolRegistry.load(REGISTRY_PATH)
    request = create_task_request(
        TaskProposal.model_validate(proposal_payload),
        registry,
        source_commit="a" * 40,
        task_id="mtask-" + "a" * 32,
    )
    result = result_factory(request, registry)
    path = tmp_path / "result_bank.json"
    path.write_text(
        json.dumps(
            {
                "records": [
                    {
                        "record_id": "fixture-record",
                        "compute_signature": compute_signature_for_request(request),
                        "request": request.model_dump(mode="json"),
                        "result": result.model_dump(mode="json"),
                        "provenance": {"purpose": "contract test only"},
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    return JSONMechanismResultBank(path, registry=registry)


def _hypothesis_payload(
    *,
    hypothesis_id: str,
    mechanism_id: str,
    rank: int,
    role: str,
    probability: float,
) -> dict[str, Any]:
    return {
        "hypothesis_id": hypothesis_id,
        "mechanism_id": mechanism_id,
        "variant_ids": ["EVAL-HYPOTHESIS-VARIANT-1"],
        "rank": rank,
        "role": role,
        "probability": probability,
        "rationale": (
            "The A1-domain variant leaves a falsifiable gain-versus-loss-of-function question."
        ),
        "causal_chain": [
            "The variant perturbs the local A1 conformational ensemble.",
            "The altered ensemble changes access to a functional interaction surface.",
        ],
        "testable_predictions": [
            "A matched-reference assay will show a mechanism-specific directional difference."
        ],
        "falsifiers": [
            "A calibrated matched-reference result in the opposite direction would falsify this mechanism."
        ],
        "evidence_refs": [],
        "counterevidence_refs": [],
        "evidence_gaps": ["No calibrated matched-reference functional result is currently available."],
        "query_concepts": ["VWF A1 matched-reference functional mechanism"],
        "subtype_targets": [],
    }


def _hypothesis_set_payload(revision: str = "initial") -> dict[str, Any]:
    return {
        "schema_version": "vwd-mechanism-hypotheses-v1",
        "revision": revision,
        "hypotheses": [
            _hypothesis_payload(
                hypothesis_id="H1",
                mechanism_id="M6_2B_A1_GOF",
                rank=1,
                role="leading",
                probability=0.45,
            ),
            _hypothesis_payload(
                hypothesis_id="H2",
                mechanism_id="M7_2M_A1_DISORDER",
                rank=2,
                role="competing",
                probability=0.40,
            ),
            _hypothesis_payload(
                hypothesis_id="H3",
                mechanism_id="M_UNKNOWN",
                rank=3,
                role="unknown",
                probability=0.15,
            ),
        ],
        "clinical_summary": (
            "The masked clinical and molecular inputs support a competitive A1 mechanism question."
        ),
        "uncertainty_statement": (
            "Available evidence does not yet distinguish gain of function from loss of function."
        ),
    }


def test_hypothesis_set_requires_a_leader_competitor_and_unknown_open_set() -> None:
    hypothesis_set = MechanismHypothesisSet.model_validate(_hypothesis_set_payload())

    assert hypothesis_set.revision == "initial"
    assert hypothesis_set.hypotheses[0].role == "leading"
    assert any(item.role == "competing" for item in hypothesis_set.hypotheses)
    assert [item.mechanism_id for item in hypothesis_set.hypotheses].count("M_UNKNOWN") == 1
    assert sum(item.probability for item in hypothesis_set.hypotheses) == pytest.approx(1.0)

    missing_unknown = _hypothesis_set_payload()
    missing_unknown["hypotheses"][2]["mechanism_id"] = "M8_2M_A1_HYPERSTABLE"
    missing_unknown["hypotheses"][2]["role"] = "competing"
    with pytest.raises(ValidationError, match="M_UNKNOWN"):
        MechanismHypothesisSet.model_validate(missing_unknown)

    no_known_competitor = _hypothesis_set_payload()
    no_known_competitor["hypotheses"] = [
        no_known_competitor["hypotheses"][0],
        no_known_competitor["hypotheses"][2],
    ]
    with pytest.raises(ValidationError, match="at least 3 items"):
        MechanismHypothesisSet.model_validate(no_known_competitor)


@pytest.mark.parametrize(
    "leak",
    [
        "CASE_T2B_001",
        "reported_acmg says pathogenic",
        "benign_reported=true",
        "interpretation_constraints from author",
        "gold label is type 2B",
    ],
)
def test_hypothesis_contract_rejects_masked_evaluation_label_leakage(leak: str) -> None:
    payload = _hypothesis_set_payload()
    payload["hypotheses"][0]["rationale"] += f" Hidden source: {leak}."

    with pytest.raises(ValidationError, match="masked evaluation labels"):
        MechanismHypothesisSet.model_validate(payload)


def test_compute_decision_contains_scientific_voi_not_backend_route() -> None:
    decision = MechanismComputeDecision.model_validate(
        {
            "action": "compute",
            "selected_hypothesis_id": "H1",
            "competing_hypothesis_ids": ["H2", "H3"],
            "protocol_id": "VWF_A1_2B_GOF_LEGAN2023_V1",
            "evidence_sufficiency": "ambiguous",
            "expected_information_gain": 0.42,
            "missing_evidence": ["calibrated A1 mechanism readout"],
            "why_this_changes_decision": (
                "The protocol can discriminate the two leading molecular mechanisms."
            ),
        }
    )
    assert decision.action == "compute"

    mixed_policy_and_backend = decision.model_dump(mode="json")
    mixed_policy_and_backend["route"] = "replay"
    with pytest.raises(ValidationError, match="Extra inputs are not permitted"):
        MechanismComputeDecision.model_validate(mixed_policy_and_backend)


def test_compute_decision_rejects_adequate_evidence_and_self_competition() -> None:
    base = {
        "action": "compute",
        "selected_hypothesis_id": "H1",
        "competing_hypothesis_ids": ["H2"],
        "protocol_id": "VWF_A1_2B_GOF_LEGAN2023_V1",
        "evidence_sufficiency": "ambiguous",
        "expected_information_gain": 0.42,
        "missing_evidence": ["calibrated A1 mechanism readout"],
        "why_this_changes_decision": (
            "The protocol can discriminate the two leading molecular mechanisms."
        ),
    }

    adequate = deepcopy(base)
    adequate["evidence_sufficiency"] = "adequate"
    with pytest.raises(ValidationError, match="not allowed when current evidence is adequate"):
        MechanismComputeDecision.model_validate(adequate)

    self_competing = deepcopy(base)
    self_competing["competing_hypothesis_ids"] = ["H1"]
    with pytest.raises(ValidationError, match="cannot compete with itself"):
        MechanismComputeDecision.model_validate(self_competing)


def test_unknown_hypothesis_requires_nonzero_probability() -> None:
    payload = _hypothesis_set_payload()
    payload["hypotheses"][0]["probability"] = 0.60
    payload["hypotheses"][1]["probability"] = 0.40
    payload["hypotheses"][2]["probability"] = 0.0

    with pytest.raises(ValidationError, match="non-zero probability"):
        MechanismHypothesisSet.model_validate(payload)


def test_default_graph_places_hypothesis_first_and_preserves_blinding() -> None:
    result = build_workflow(DeterministicLLMProvider()).invoke(
        {"run_id": "hypothesis-order", "case": _case(), "trace": [], "provider_calls": []}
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
    assert result["mechanism_compute_decision"].action == "compute"
    assert result["mechanism_compute_route"] == "skip"
    assert result["mechanism_compute_status"] == "deferred"
    for revision in (
        result["mechanism_hypotheses_initial"],
        result["mechanism_hypotheses_post_acquisition"],
        result["mechanism_hypotheses_post_compute"],
    ):
        unknown = [item for item in revision.hypotheses if item.mechanism_id == "M_UNKNOWN"]
        assert len(unknown) == 1 and unknown[0].probability > 0

    initial_audit = result["mechanism_hypothesis_audit"][0]
    assert initial_audit["stage"] == "initial"
    assert initial_audit["user_prompt"]["evidence_snapshot"] == []
    serialized_prompt = json.dumps(initial_audit["user_prompt"], ensure_ascii=False).casefold()
    for forbidden in (
        "case_t2b_",
        "reported_acmg",
        "benign_reported",
        "interpretation_constraints",
        "mechanism_result",
        "result_bank.json",
    ):
        assert forbidden not in serialized_prompt
    assert result["final_opinion"].mechanism_hypotheses_initial is not None
    assert result["final_opinion"].mechanism_hypotheses_final is not None
    assert result["final_opinion"].mechanism_compute_decision is not None


def test_deterministic_acquisition_plan_is_hypothesis_linked_and_challenge_seeking() -> None:
    result = build_workflow(DeterministicLLMProvider()).invoke(
        {"run_id": "hypothesis-acquisition", "case": _case(), "trace": [], "provider_calls": []}
    )
    variant = result["case"].variants[0]
    initial = result["mechanism_hypotheses_initial"]
    directed = AgenticEvidenceAcquirer._deterministic_queue(variant, initial)
    directed_calls = [item for item in directed if item["evidence_goal"] != "baseline"]

    assert directed_calls
    assert all(item["hypothesis_ids"] for item in directed_calls)
    assert all(item["expected_discriminator"] for item in directed_calls)
    assert {item["evidence_goal"] for item in directed_calls} >= {"support", "challenge", "discriminate"}

    legacy = AgenticEvidenceAcquirer._deterministic_queue(variant, None)
    assert all(item["evidence_goal"] == "baseline" for item in legacy)
    assert all(item["hypothesis_ids"] == [] for item in legacy)
    assert all(item["expected_discriminator"] is None for item in legacy)


def test_scientific_compute_decision_is_independent_of_replay_availability(
    tmp_path: Path,
) -> None:
    case = _case()
    skip_result = build_workflow(DeterministicLLMProvider()).invoke(
        {"run_id": "skip-route", "case": case, "trace": [], "provider_calls": []}
    )
    empty_bank_path = tmp_path / "empty_bank.json"
    empty_bank_path.write_text('{"records": []}', encoding="utf-8")
    registry = ProtocolRegistry.load(REGISTRY_PATH)
    empty_bank = JSONMechanismResultBank(empty_bank_path, registry=registry)
    replay_result = build_workflow(
        DeterministicLLMProvider(),
        mechanism_execution_mode="replay",
        mechanism_result_provider=empty_bank,
    ).invoke({"run_id": "replay-route", "case": case, "trace": [], "provider_calls": []})

    assert (
        skip_result["mechanism_compute_decision"].model_dump(mode="json")
        == replay_result["mechanism_compute_decision"].model_dump(mode="json")
    )
    assert skip_result["mechanism_compute_route"] == "skip"
    assert replay_result["mechanism_compute_route"] == "replay"
    assert replay_result["mechanism_compute_status"] == "replay_miss"
    planner_prompt = replay_result["mechanism_compute_audit"][0]["user_prompt"]
    assert "result_provider_available" not in planner_prompt
    assert "selected_route" not in planner_prompt
    assert str(empty_bank_path) not in json.dumps(planner_prompt)


def test_exact_replay_updates_supported_hypothesis_and_miss_does_not(
    tmp_path: Path,
) -> None:
    case = _case()
    baseline = build_workflow(DeterministicLLMProvider()).invoke(
        {"run_id": "proposal", "case": case, "trace": [], "provider_calls": []}
    )
    bank = _result_bank(tmp_path, baseline["mechanism_task_proposal"])
    replayed = build_workflow(
        DeterministicLLMProvider(),
        mechanism_execution_mode="replay",
        mechanism_result_provider=bank,
    ).invoke({"run_id": "replayed", "case": case, "trace": [], "provider_calls": []})

    before = {
        item.mechanism_id: item.probability
        for item in replayed["mechanism_hypotheses_post_acquisition"].hypotheses
    }
    after = {
        item.mechanism_id: item
        for item in replayed["mechanism_hypotheses_post_compute"].hypotheses
    }
    assert replayed["mechanism_compute_status"] == "replayed"
    assert replayed["result_status"] == "completed"
    assert after["M6_2B_A1_GOF"].probability >= before["M6_2B_A1_GOF"]
    assert any(
        ref.startswith("Observation/mechanism-result-")
        for ref in after["M6_2B_A1_GOF"].evidence_refs
    )
    mechanism_ref = next(
        ref
        for ref in after["M6_2B_A1_GOF"].evidence_refs
        if ref.startswith("Observation/mechanism-result-")
    )
    assert replayed["reasoning_agent_audit"]["fallback_used"] is False
    final_mechanism_assessment = next(
        assessment
        for assessment in replayed["final_opinion"].computational_assessments
        if assessment.evidence_ref == mechanism_ref
    )
    assert final_mechanism_assessment.signal_assessment == "supports"
    assert "M6_2B_A1_GOF" in final_mechanism_assessment.affected_mechanisms

    unmatched = build_workflow(
        DeterministicLLMProvider(),
        mechanism_execution_mode="replay",
        mechanism_result_provider=bank,
    ).invoke(
        {"run_id": "replay-miss", "case": _case("CASE_T2B_002"), "trace": [], "provider_calls": []}
    )
    assert unmatched["mechanism_compute_status"] == "replay_miss"
    assert [
        (item.mechanism_id, item.probability)
        for item in unmatched["mechanism_hypotheses_post_compute"].hypotheses
    ] == [
        (item.mechanism_id, item.probability)
        for item in unmatched["mechanism_hypotheses_post_acquisition"].hypotheses
    ]


def test_replay_bank_rejects_invalid_signature_result_mismatch_and_cross_case_lookup(
    tmp_path: Path,
) -> None:
    case = _case()
    baseline = build_workflow(DeterministicLLMProvider()).invoke(
        {"run_id": "strict-bank-proposal", "case": case, "trace": [], "provider_calls": []}
    )
    proposal_payload = baseline["mechanism_task_proposal"]
    registry = ProtocolRegistry.load(REGISTRY_PATH)
    request = create_task_request(
        TaskProposal.model_validate(proposal_payload),
        registry,
        source_commit="a" * 40,
        task_id="mtask-" + "b" * 32,
    )
    result = _completed_result(request, registry)
    record = {
        "record_id": "strict-bank-record",
        "compute_signature": compute_signature_for_request(request),
        "request": request.model_dump(mode="json"),
        "result": result.model_dump(mode="json"),
        "provenance": {"purpose": "strict replay contract test"},
    }

    invalid_signature = deepcopy(record)
    invalid_signature["compute_signature"] = "sha256:" + "0" * 64
    invalid_signature_path = tmp_path / "invalid_signature_bank.json"
    invalid_signature_path.write_text(
        json.dumps({"records": [invalid_signature]}),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="compute_signature does not match its request"):
        JSONMechanismResultBank(invalid_signature_path, registry=registry)

    mismatched_result = deepcopy(record)
    mismatched_result["result"]["request_digest"] = "sha256:" + "1" * 64
    mismatched_result_path = tmp_path / "mismatched_result_bank.json"
    mismatched_result_path.write_text(
        json.dumps({"records": [mismatched_result]}),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Result does not match the exact task/protocol snapshot"):
        JSONMechanismResultBank(mismatched_result_path, registry=registry)

    valid_path = tmp_path / "valid_strict_bank.json"
    valid_path.write_text(json.dumps({"records": [record]}), encoding="utf-8")
    bank = JSONMechanismResultBank(valid_path, registry=registry)
    cross_case_proposal = deepcopy(proposal_payload)
    cross_case_proposal["patient_id"] = "EVAL-DIFFERENT-PATIENT"
    assert bank.lookup(cross_case_proposal) is None


def test_contradicted_replay_lowers_selected_hypothesis_and_raises_competitor(
    tmp_path: Path,
) -> None:
    case = _case()
    baseline = build_workflow(DeterministicLLMProvider()).invoke(
        {"run_id": "contradiction-proposal", "case": case, "trace": [], "provider_calls": []}
    )

    def contradictory_result(request: Any, registry: ProtocolRegistry) -> MechanismTaskResult:
        return _completed_result(
            request,
            registry,
            supports=["M7_2M_A1_DISORDER"],
            contradicts=[request.hypothesis.mechanism_id],
        )

    bank = _result_bank(
        tmp_path,
        baseline["mechanism_task_proposal"],
        result_factory=contradictory_result,
    )
    replayed = build_workflow(
        DeterministicLLMProvider(),
        mechanism_execution_mode="replay",
        mechanism_result_provider=bank,
    ).invoke(
        {"run_id": "contradicted-replay", "case": case, "trace": [], "provider_calls": []}
    )

    before = {
        item.mechanism_id: item
        for item in replayed["mechanism_hypotheses_post_acquisition"].hypotheses
    }
    after = {
        item.mechanism_id: item
        for item in replayed["mechanism_hypotheses_post_compute"].hypotheses
    }
    assert replayed["result_status"] == "completed"
    assert after["M6_2B_A1_GOF"].probability < before["M6_2B_A1_GOF"].probability
    assert after["M7_2M_A1_DISORDER"].probability > before["M7_2M_A1_DISORDER"].probability
    assert any(
        ref.startswith("Observation/mechanism-result-")
        for ref in after["M6_2B_A1_GOF"].counterevidence_refs
    )
    assert any(
        ref.startswith("Observation/mechanism-result-")
        for ref in after["M7_2M_A1_DISORDER"].evidence_refs
    )
    assert next(
        assessment
        for assessment in replayed["final_opinion"].computational_assessments
        if assessment.evidence_ref.startswith("Observation/mechanism-result-")
    ).signal_assessment == "contradicts"


def test_hypothesis_revision_cannot_reassign_stable_ids() -> None:
    previous = MechanismHypothesisSet.model_validate(_hypothesis_set_payload("initial"))
    revised_payload = _hypothesis_set_payload("post_acquisition")
    revised_payload["hypotheses"][0]["hypothesis_id"] = "H2"
    revised_payload["hypotheses"][1]["hypothesis_id"] = "H1"
    revised = MechanismHypothesisSet.model_validate(revised_payload)

    with pytest.raises(ValueError, match="Hypothesis ID changed for retained mechanism"):
        _validate_hypothesis_revision_continuity(previous, revised)


def test_post_compute_result_references_must_match_assessment_direction() -> None:
    result_ref = "Observation/mechanism-result-direction-test"
    previous = MechanismHypothesisSet.model_validate(_hypothesis_set_payload("initial"))
    revised_payload = _hypothesis_set_payload("post_compute")
    revised_payload["hypotheses"][0]["counterevidence_refs"] = [result_ref]
    revised = MechanismHypothesisSet.model_validate(revised_payload)

    with pytest.raises(ValueError, match="only as supporting evidence"):
        _validate_post_compute_direction(
            previous,
            revised,
            {"supports": ["M6_2B_A1_GOF"], "contradicts": []},
            new_evidence_refs={result_ref},
        )


def test_noncompleted_result_cannot_make_directional_mechanism_claims() -> None:
    case = _case()
    baseline = build_workflow(DeterministicLLMProvider()).invoke(
        {"run_id": "noncompleted-contract", "case": case, "trace": [], "provider_calls": []}
    )
    registry = ProtocolRegistry.load(REGISTRY_PATH)
    request = create_task_request(
        TaskProposal.model_validate(baseline["mechanism_task_proposal"]),
        registry,
        source_commit="a" * 40,
        task_id="mtask-" + "d" * 32,
    )
    result = _inconclusive_result(request, registry).model_copy(
        update={
            "mechanism_assessment": MechanismAssessment(
                supports=[request.hypothesis.mechanism_id],
                contradicts=[],
                indeterminate=[],
                confidence="low",
                reasons=["Invalid directional claim despite failed quality control."],
            )
        }
    )

    with pytest.raises(ValueError, match="cannot make directional mechanism claims"):
        validate_task_result(result, request, registry)


def test_inconclusive_replay_never_changes_hypothesis_direction(tmp_path: Path) -> None:
    case = _case()
    baseline = build_workflow(DeterministicLLMProvider()).invoke(
        {"run_id": "proposal-inconclusive", "case": case, "trace": [], "provider_calls": []}
    )
    bank = _result_bank(
        tmp_path,
        baseline["mechanism_task_proposal"],
        result_factory=_inconclusive_result,
    )
    result = build_workflow(
        DeterministicLLMProvider(),
        mechanism_execution_mode="replay",
        mechanism_result_provider=bank,
    ).invoke(
        {"run_id": "inconclusive", "case": case, "trace": [], "provider_calls": []}
    )

    assert result["mechanism_compute_status"] == "replayed"
    assert result["result_status"] == "inconclusive"
    assert [
        (item.mechanism_id, item.probability)
        for item in result["mechanism_hypotheses_post_compute"].hypotheses
    ] == [
        (item.mechanism_id, item.probability)
        for item in result["mechanism_hypotheses_post_acquisition"].hypotheses
    ]
    assert result["mechanism_hypothesis_audit"][-1]["provider_invoked"] is False
    assert result["mechanism_hypothesis_audit"][-1]["directional_update_applied"] is False


def _git(repo: Path, *args: str) -> str:
    completed = subprocess.run(
        ["git", *args],
        cwd=repo,
        check=True,
        capture_output=True,
        text=True,
    )
    return completed.stdout.strip()


def _committed_registry_repo(tmp_path: Path) -> tuple[Path, ProtocolRegistry, str]:
    repo = tmp_path / "async-client"
    repo.mkdir()
    _git(repo, "init", "-b", "main")
    registry_path = repo / "protocols/vwd_mechanistic_v1/registry.json"
    registry_path.parent.mkdir(parents=True)
    registry_path.write_text(REGISTRY_PATH.read_text(encoding="utf-8"), encoding="utf-8")
    _git(repo, "add", "protocols/vwd_mechanistic_v1/registry.json")
    _git(
        repo,
        "-c",
        "user.name=Test",
        "-c",
        "user.email=test@example.invalid",
        "commit",
        "-m",
        "registry",
    )
    return repo, ProtocolRegistry.load(registry_path), _git(repo, "rev-parse", "HEAD")


def test_parent_graph_interrupts_and_resumes_async_mechanism_compute(
    tmp_path: Path,
) -> None:
    repo, registry, commit = _committed_registry_repo(tmp_path)
    registry_path = repo / "protocols/vwd_mechanistic_v1/registry.json"
    store = MechanismTaskStore(repo / "mechanism_tasks")
    subgraph = build_mechanism_compute_workflow(
        repo_root=repo,
        registry_path=registry_path,
        store_root=store.root,
    )
    graph = build_workflow(
        DeterministicLLMProvider(),
        mechanism_execution_mode="async",
        mechanism_async_workflow=subgraph,
        mechanism_registry_path=registry_path,
        mechanism_artifact_root=repo,
        checkpointer=MemorySaver(),
    )
    config = {"configurable": {"thread_id": "parent-async-contract"}}
    first = graph.invoke(
        {
            "run_id": "parent-async",
            "case": _case(),
            "trace": [],
            "provider_calls": [],
            "source_commit": commit,
        },
        config,
    )
    assert first["mechanism_compute_status"] == "proposed"
    assert first["__interrupt__"]

    task_ids = [item.name for item in (store.root / "requests").iterdir() if item.is_dir()]
    assert len(task_ids) == 1
    request = store.load_request(task_ids[0], registry)
    store.accept_result(_completed_result(request, registry), request, registry)
    resumed = graph.invoke(Command(resume={"result_available": True}), config)

    assert resumed["status"] == "completed"
    assert resumed["mechanism_compute_status"] == "ingested"
    assert resumed["result_status"] == "completed"
    assert resumed["reasoning_agent_audit"]["fallback_used"] is False
    final_assessment = next(
        assessment
        for assessment in resumed["final_opinion"].computational_assessments
        if assessment.evidence_ref.startswith("Observation/mechanism-result-")
    )
    assert final_assessment.signal_assessment == "supports"
    assert [event.node for event in resumed["trace"]][-3:] == [
        "capture_async_mechanism_result",
        "update_mechanism_hypotheses",
        "integrate_reasoning_and_report",
    ]
