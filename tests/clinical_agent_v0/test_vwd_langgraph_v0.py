from __future__ import annotations

from pathlib import Path
import sys
from types import SimpleNamespace

import pytest


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.vwd_clinical_agent.azure import DeterministicLLMProvider
from src.vwd_clinical_agent.graph import build_workflow
from src.vwd_clinical_agent.workbook import LocalWorkbookProvider, observed_value, parse_case_ref
from scripts.run_vwd_langgraph_v0 import (
    pending_interrupt_payloads,
    valid_final_report,
    validate_resume_contract,
    workflow_source_digest,
)


WORKBOOK = ROOT / "data/clinical_agent_pilot/vwd_agentic_workflow_deidentified_v3.xlsx"


def test_workbook_patient_and_variant_counts() -> None:
    cases, audit = LocalWorkbookProvider(WORKBOOK).load_cases()
    assert audit["unique_patients"] == 47
    assert audit["first_level_rows"] == 59
    assert audit["variant_rows"] == 59
    assert len(cases) == 47


def test_benign_suffix_is_not_a_new_patient() -> None:
    assert parse_case_ref("CASE_021_VARIANT_2_BENIGN") == ("CASE_021", 2, True)
    cases, _ = LocalWorkbookProvider(WORKBOOK).load_cases()
    case = next(case for case in cases if case.source_lookup_id == "CASE_021")
    assert len(case.variants) == 2
    assert case.patient_id.startswith("EVAL-")
    assert all(variant.benign_reported is False for variant in case.variants)
    assert "BENIGN" not in case.model_dump_json()


def test_zero_is_observed_and_na_is_missing() -> None:
    zero = observed_value(0)
    assert zero.observed is True and zero.value == 0
    missing = observed_value("NA")
    assert missing.observed is False and missing.missing_reason == "not_available"


def test_graph_smoke_and_safety_gate() -> None:
    cases, _ = LocalWorkbookProvider(WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_024")
    graph = build_workflow(DeterministicLLMProvider())
    result = graph.invoke(
        {
            "run_id": "test-run",
            "case": case,
            "mode": "retrospective",
            "trace": [],
            "provider_calls": [],
        }
    )
    assert result["status"] == "completed"
    assert result["reasoning_agent_audit"]["fallback_used"] is False
    assert valid_final_report(result) is True
    assert result["final_opinion"].abstention is True
    assert result["final_opinion"].expert_review_required is True
    assert all(variant.phase_status == "unknown" for variant in result["variants"])
    assert result["second_level_status"] == "not_observed"
    assert all(action.action_code != "UNKNOWN_ACTION" for action in result["recommended_actions"])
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


def test_completed_fallback_is_not_counted_as_a_valid_final_report() -> None:
    assert valid_final_report(
        {
            "status": "completed",
            "acquisition_complete": True,
            "final_opinion": {"opinion": "fallback placeholder"},
            "reasoning_agent_audit": {"fallback_used": True, "evidence_contract_issues": []},
        }
    ) is False


def test_nested_mechanism_interrupt_is_flattened_once_for_operator_handoff() -> None:
    interrupt = SimpleNamespace(
        id="interrupt-1",
        value={
            "kind": "awaiting_mechanism_compute",
            "task_id": "mtask-" + "a" * 32,
            "expected_result": "/tmp/result.json",
        },
    )
    nested = SimpleNamespace(tasks=(), interrupts=(interrupt,))
    task = SimpleNamespace(
        name="run_mechanism_async",
        path=("__pregel_pull", "run_mechanism_async"),
        interrupts=(interrupt,),
        state=nested,
    )
    snapshot = SimpleNamespace(tasks=(task,), interrupts=(interrupt,))

    pending = pending_interrupt_payloads(snapshot)

    assert pending == [
        {
            "interrupt_id": "interrupt-1",
            "node": "run_mechanism_async",
            "task_path": ["__pregel_pull", "run_mechanism_async"],
            "payload": {
                "kind": "awaiting_mechanism_compute",
                "task_id": "mtask-" + "a" * 32,
                "expected_result": "/tmp/result.json",
            },
        }
    ]


def test_resume_contract_rejects_changed_experiment_configuration() -> None:
    validate_resume_contract({"workflow": "v2", "provider": "fixture"}, {
        "workflow": "v2",
        "provider": "fixture",
    })
    with pytest.raises(SystemExit, match="Resume contract mismatch"):
        validate_resume_contract(
            {"workflow": "v2", "provider": "fixture"},
            {"workflow": "v2", "provider": "azure"},
        )


def test_workflow_source_digest_is_content_addressed() -> None:
    digest = workflow_source_digest()
    assert digest.startswith("sha256:")
    assert len(digest) == len("sha256:") + 64


def test_each_agent_node_falls_back_without_retry_when_llm_json_fails() -> None:
    class BrokenLLM:
        name = "broken_llm"
        version = "test"
        deployment = "test"
        calls = 0

        def complete_json(self, system_prompt: str, user_prompt: str) -> dict:
            self.calls += 1
            raise ValueError("truncated JSON; no automatic paid retry was attempted")

    cases, _ = LocalWorkbookProvider(WORKBOOK).load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_001")
    provider = BrokenLLM()
    result = build_workflow(provider).invoke(
        {
            "run_id": "fallback-test",
            "case": case,
            "mode": "retrospective",
            "trace": [],
            "provider_calls": [],
            "second_level_environment": "auto_unavailable",
        }
    )
    # Initial hypothesis, post-acquisition revision, VOI planning, and final
    # reasoning are four independent agent nodes. Each is attempted exactly
    # once; no hidden transport or contract-repair retry is made after an
    # exception that returned no draft.
    assert provider.calls == 4
    assert result["status"] == "completed"
    assert result["llm_provider"] == "deterministic_policy_fallback"
    assert any(flag.code == "llm_json_fallback" for flag in result["safety_flags"])
    assert any(call.get("provider") == "broken_llm" and call.get("automatic_retry") is False for call in result["provider_calls"])
