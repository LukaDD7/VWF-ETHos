from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path

import pytest

from scripts.evaluate_mechanism_policy import (
    LoadedState,
    apply_gold,
    evaluate_state,
    load_states,
    main,
    summarize,
)


def hypothesis(
    hypothesis_id: str,
    mechanism_id: str,
    rank: int,
    role: str,
    probability: float,
    query_concepts: list[str],
) -> dict:
    return {
        "hypothesis_id": hypothesis_id,
        "mechanism_id": mechanism_id,
        "variant_ids": ["p.Val1316Met"],
        "rank": rank,
        "role": role,
        "probability": probability,
        "rationale": "This is a sufficiently detailed and falsifiable mechanism rationale.",
        "causal_chain": ["molecular state changes", "platelet interaction changes"],
        "testable_predictions": ["A matched assay separates this mechanism."],
        "falsifiers": ["A calibrated result in the opposite direction."],
        "evidence_refs": [],
        "counterevidence_refs": [],
        "evidence_gaps": ["A mechanism-linked measurement is missing."],
        "query_concepts": query_concepts,
        "subtype_targets": [],
    }


def hypothesis_set(
    revision: str = "initial",
    *,
    probabilities: tuple[float, float, float] = (0.45, 0.40, 0.15),
    hypothesis_ids: tuple[str, str, str] = ("H1", "H2", "H3"),
) -> dict:
    payload = {
        "schema_version": "vwd-mechanism-hypotheses-v1",
        "revision": revision,
        "registry_digest": "registry-digest-v1",
        "evidence_snapshot_digest": f"evidence-digest-{revision}",
        "hypotheses": [
            hypothesis(
                hypothesis_ids[0],
                "M6_2B_A1_GOF",
                1,
                "leading",
                probabilities[0],
                ["A1 gain of function GPIb"],
            ),
            hypothesis(
                hypothesis_ids[1],
                "M7_2M_A1_DISORDER",
                2,
                "competing",
                probabilities[1],
                ["A1 disorder loss of function"],
            ),
            hypothesis(
                hypothesis_ids[2],
                "M_UNKNOWN",
                3,
                "unknown",
                probabilities[2],
                ["alternative mechanism"],
            ),
        ],
        "clinical_summary": "The case has an A1 variant with ambiguous functional direction.",
        "uncertainty_statement": "Available evidence cannot yet separate gain from loss of function.",
    }
    if revision != "initial":
        payload["parent_revision_digest"] = f"parent-digest-{revision}"
    return payload


def complete_state() -> dict:
    initial = hypothesis_set()
    post_acquisition = hypothesis_set("post_acquisition")
    post_compute = hypothesis_set(
        "post_compute", probabilities=(0.55, 0.30, 0.15)
    )
    return {
        "run_id": "run-1",
        "case": {"patient_id": "EVAL-TEST"},
        "mechanism_hypotheses_initial": initial,
        "mechanism_hypotheses_post_acquisition": post_acquisition,
        "mechanism_hypotheses_post_compute": post_compute,
        "mechanism_hypotheses": post_compute,
        "mechanism_compute_decision": {
            "action": "compute",
            "selected_hypothesis_id": "H1",
            "competing_hypothesis_ids": ["H2", "H3"],
            "protocol_id": "VWF_A1_2B_GOF_LEGAN2023_V1",
            "evidence_sufficiency": "ambiguous",
            "expected_information_gain": 0.42,
            "missing_evidence": ["calibrated A1 functional direction"],
            "why_this_changes_decision": "A calibrated result would separate the two leading mechanisms.",
        },
        "mechanism_compute_route": "replay",
        "mechanism_compute_status": "replayed",
        "mechanism_result": {
            "status": "completed",
            "source": "result_bank_replay",
            "mechanism_assessment": {
                "supports": ["M6_2B_A1_GOF"],
                "contradicts": ["M7_2M_A1_DISORDER"],
                "indeterminate": ["M_UNKNOWN"],
            },
        },
        "mechanism_fhir_bundle": {"resourceType": "Bundle", "entry": []},
        "acquisition_complete": True,
        "acquisition_agent_log": [
            {
                "tool": "pubmed_eutils",
                "tool_status": "ok",
                "resolved_arguments": {
                    "query": "VWF A1 gain of function GPIb versus disorder loss of function",
                    "target_hypotheses": ["H1", "H2"],
                },
                "validated_decision": {
                    "action": "call_tool",
                    "tool": "pubmed_eutils",
                    "operation": "search",
                    "arguments": {},
                    "hypothesis_ids": ["H1"],
                    "evidence_goal": "challenge",
                    "expected_discriminator": (
                        "Evidence showing normal or reduced platelet binding would challenge H1."
                    ),
                },
            },
            {
                "tool": "pubmed_eutils",
                "tool_status": "ok",
                "resolved_arguments": {
                    "query": "VWF A1 disorder loss of function platelet binding",
                    "target_hypotheses": ["H1", "H2"],
                },
                "validated_decision": {
                    "action": "call_tool",
                    "tool": "pubmed_eutils",
                    "operation": "search",
                    "arguments": {},
                    "hypothesis_ids": ["H1", "H2"],
                    "evidence_goal": "discriminate",
                    "expected_discriminator": (
                        "Opposite platelet-binding directions separate H1 from H2."
                    ),
                },
            }
        ],
        "mechanism_hypothesis_audit": [
            {"stage": "initial", "fallback_used": False},
            {"stage": "post_acquisition", "fallback_used": False},
            {"stage": "post_compute", "fallback_used": False},
        ],
        "mechanism_compute_audit": [
            {"stage": "mechanism_compute_planning", "fallback_used": False}
        ],
        "final_opinion": {"abstention": False},
    }


def test_evaluates_real_workflow_contract_and_optional_gold(tmp_path: Path) -> None:
    row = evaluate_state(LoadedState(complete_state(), tmp_path / "final_state.json"))
    assert row["schema_valid"] is True
    assert row["all_revision_schemas_valid"] is True
    assert row["revision_schema_errors"] == {
        "mechanism_hypotheses_initial": [],
        "mechanism_hypotheses_post_acquisition": [],
        "mechanism_hypotheses_post_compute": [],
    }
    assert row["hypothesis_provenance_complete"] is True
    assert row["hypothesis_id_stability"] is True
    assert row["compute_decision_schema_valid"] is True
    assert row["candidate_hypotheses"] == [
        "M6_2B_A1_GOF",
        "M7_2M_A1_DISORDER",
        "M_UNKNOWN",
    ]
    assert row["selected_hypothesis"] == "M6_2B_A1_GOF"
    assert row["selected_hypothesis_id"] == "H1"
    assert row["m_unknown_retained"] is True
    assert row["competing_hypothesis_count"] == 2
    assert row["hypothesis_query_coverage"] == 1.0
    assert row["voi_decision"] == "compute"
    assert row["voi_decision_present"] is True
    assert row["compute_requested"] is True
    assert row["compute_hit"] is True
    assert row["compute_replayed"] is True
    assert row["acquisition_complete"] is True
    assert row["acquisition_tool_call_count"] == 2
    assert row["hypothesis_linked_call_count"] == 2
    assert row["hypothesis_linked_call_rate"] == 1.0
    assert row["hypothesis_directed_call_count"] == 2
    assert row["directed_call_contract_rate"] == 1.0
    assert row["challenge_call_count"] == 1
    assert row["discriminate_call_count"] == 1
    assert row["anti_confirmation_search_present"] is True
    assert row["mechanism_hypothesis_revision_audit_count"] == 3
    assert row["mechanism_hypothesis_fallback_count"] == 0
    assert row["mechanism_hypothesis_fallback_free"] is True
    assert row["mechanism_compute_planning_fallback_count"] == 0
    assert row["mechanism_compute_planning_fallback_free"] is True
    assert row["post_compute_directional_update_expected"] is True
    assert row["post_compute_update_valid"] is True
    assert row["non_directional_result_preserved"] is None
    assert row["abstention"] is False

    row = apply_gold(
        row,
        {
            "case_id": "EVAL-TEST",
            "acceptable_mechanisms": ["M6_2B_A1_GOF"],
            "required_query_concepts": ["GPIb", ["loss of function", "functional loss"]],
            "compute_expected": True,
            "abstention_expected": False,
            "acceptable_protocols": ["VWF_A1_2B_GOF_LEGAN2023_V1"],
        },
    )
    assert row["gold_mechanism_recall"] == 1.0
    assert row["gold_selected_mechanism_hit"] is True
    assert row["gold_query_concept_coverage"] == 1.0
    assert row["gold_compute_decision_correct"] is True
    assert row["gold_abstention_correct"] is True
    assert row["gold_protocol_hit"] is True

    summary = summarize([row], voi_threshold=0.10)
    assert summary["schema_validity"]["rate"] == 1.0
    assert summary["all_revision_schema_validity"]["rate"] == 1.0
    assert summary["hypothesis_provenance_completeness"]["rate"] == 1.0
    assert summary["hypothesis_id_stability"]["rate"] == 1.0
    assert summary["hypothesis_fallback_free"]["rate"] == 1.0
    assert summary["compute_planning_fallback_free"]["rate"] == 1.0
    assert summary["m_unknown_retention"]["rate"] == 1.0
    assert summary["hypothesis_query_coverage"]["micro_rate"] == 1.0
    assert summary["acquisition_complete"]["rate"] == 1.0
    assert summary["hypothesis_linked_call_rate"]["mean"] == 1.0
    assert summary["directed_call_contract_rate"]["mean"] == 1.0
    assert summary["anti_confirmation_search"]["rate"] == 1.0
    assert summary["compute_hit"]["rate"] == 1.0
    assert summary["compute_replay"]["rate"] == 1.0
    assert summary["post_compute_update_validity"]["rate"] == 1.0
    assert summary["abstention"]["rate"] == 0.0


def test_unknown_must_survive_all_available_revisions(tmp_path: Path) -> None:
    state = complete_state()
    post_compute = hypothesis_set("post_compute")
    post_compute["hypotheses"] = post_compute["hypotheses"][:2]
    post_compute["hypotheses"][0]["probability"] = 0.55
    post_compute["hypotheses"][1]["probability"] = 0.45
    state["mechanism_hypotheses_post_compute"] = post_compute
    state["mechanism_hypotheses"] = post_compute

    row = evaluate_state(LoadedState(state, tmp_path / "final_state.json"))
    assert row["schema_valid"] is True  # Initial hypothesis output remains structurally valid.
    assert row["m_unknown_retained"] is False
    assert row["m_unknown_retention_by_revision"]["mechanism_hypotheses_initial"] is True
    assert row["m_unknown_retention_by_revision"]["mechanism_hypotheses_post_compute"] is False


def test_zero_probability_unknown_does_not_receive_retention_credit(tmp_path: Path) -> None:
    state = complete_state()
    for key in (
        "mechanism_hypotheses_initial",
        "mechanism_hypotheses_post_acquisition",
        "mechanism_hypotheses_post_compute",
    ):
        revision = state[key]
        revision["hypotheses"][0]["probability"] += revision["hypotheses"][2]["probability"]
        revision["hypotheses"][2]["probability"] = 0.0
    state["mechanism_hypotheses"] = state["mechanism_hypotheses_post_compute"]

    row = evaluate_state(LoadedState(state, tmp_path / "zero-unknown.json"))

    assert row["m_unknown_retained"] is False
    assert all(value is False for value in row["m_unknown_retention_by_revision"].values())


def test_revision_metrics_detect_invalid_revision_reassigned_ids_and_provenance_gaps(
    tmp_path: Path,
) -> None:
    invalid_schema = complete_state()
    invalid_schema["mechanism_hypotheses_post_acquisition"]["hypotheses"][1]["rank"] = 1
    row = evaluate_state(LoadedState(invalid_schema, tmp_path / "invalid-schema.json"))
    assert row["schema_valid"] is True  # The independently scored initial proposal is valid.
    assert row["all_revision_schemas_valid"] is False
    assert row["revision_schema_errors"]["mechanism_hypotheses_initial"] == []
    assert "hypothesis_ranks_not_unique_contiguous" in row["revision_schema_errors"][
        "mechanism_hypotheses_post_acquisition"
    ]

    reassigned = complete_state()
    post_compute = reassigned["mechanism_hypotheses_post_compute"]
    post_compute["hypotheses"][0]["hypothesis_id"] = "H2"
    post_compute["hypotheses"][1]["hypothesis_id"] = "H1"
    reassigned["mechanism_hypotheses"] = post_compute
    row = evaluate_state(LoadedState(reassigned, tmp_path / "reassigned.json"))
    assert row["all_revision_schemas_valid"] is True
    assert row["hypothesis_id_stability"] is False
    assert row["hypothesis_provenance_complete"] is True

    missing_provenance = complete_state()
    del missing_provenance["mechanism_hypotheses_post_acquisition"][
        "evidence_snapshot_digest"
    ]
    missing_provenance["mechanism_hypotheses_post_compute"][
        "registry_digest"
    ] = "different-registry-digest"
    row = evaluate_state(
        LoadedState(missing_provenance, tmp_path / "missing-provenance.json")
    )
    assert row["all_revision_schemas_valid"] is True
    assert row["hypothesis_id_stability"] is True
    assert row["hypothesis_provenance_complete"] is False


def test_acquisition_contract_and_fallback_metrics_expose_degraded_agent_paths(
    tmp_path: Path,
) -> None:
    state = complete_state()
    del state["acquisition_agent_log"][0]["validated_decision"][
        "expected_discriminator"
    ]
    state["mechanism_hypothesis_audit"][1]["fallback_used"] = True
    state["mechanism_compute_audit"][0]["fallback_used"] = True

    row = evaluate_state(LoadedState(state, tmp_path / "degraded-policy.json"))
    assert row["acquisition_tool_call_count"] == 2
    assert row["hypothesis_linked_call_rate"] == 1.0
    assert row["hypothesis_directed_call_count"] == 2
    assert row["directed_call_contract_rate"] == 0.5
    assert row["challenge_call_count"] == 1
    assert row["discriminate_call_count"] == 1
    assert row["anti_confirmation_search_present"] is True
    assert row["mechanism_hypothesis_revision_audit_count"] == 3
    assert row["mechanism_hypothesis_fallback_count"] == 1
    assert row["mechanism_hypothesis_fallback_free"] is False
    assert row["mechanism_compute_planning_fallback_count"] == 1
    assert row["mechanism_compute_planning_fallback_free"] is False

    summary = summarize([row], voi_threshold=0.10)
    assert summary["directed_call_contract_rate"] == {
        "denominator": 1,
        "mean": 0.5,
    }
    assert summary["hypothesis_fallback_free"]["rate"] == 0.0
    assert summary["compute_planning_fallback_free"]["rate"] == 0.0


def test_post_compute_update_metrics_enforce_direction_and_no_direction_freeze(
    tmp_path: Path,
) -> None:
    wrong_direction = complete_state()
    post_compute = hypothesis_set(
        "post_compute", probabilities=(0.44, 0.41, 0.15)
    )
    wrong_direction["mechanism_hypotheses_post_compute"] = post_compute
    wrong_direction["mechanism_hypotheses"] = post_compute

    row = evaluate_state(
        LoadedState(wrong_direction, tmp_path / "wrong-direction.json")
    )
    assert row["all_revision_schemas_valid"] is True
    assert row["post_compute_directional_update_expected"] is True
    assert row["post_compute_update_valid"] is False
    assert row["non_directional_result_preserved"] is None

    no_direction = complete_state()
    no_direction["mechanism_result"]["mechanism_assessment"] = {
        "supports": [],
        "contradicts": [],
        "indeterminate": [
            "M6_2B_A1_GOF",
            "M7_2M_A1_DISORDER",
            "M_UNKNOWN",
        ],
    }
    frozen = deepcopy(no_direction["mechanism_hypotheses_post_acquisition"])
    frozen["revision"] = "post_compute"
    frozen["evidence_snapshot_digest"] = "evidence-digest-post_compute"
    frozen["parent_revision_digest"] = "parent-digest-post_compute"
    no_direction["mechanism_hypotheses_post_compute"] = frozen
    no_direction["mechanism_hypotheses"] = frozen

    row = evaluate_state(LoadedState(no_direction, tmp_path / "no-direction.json"))
    assert row["all_revision_schemas_valid"] is True
    assert row["post_compute_directional_update_expected"] is False
    assert row["non_directional_result_preserved"] is True
    assert row["post_compute_update_valid"] is True


def test_task_proposal_shape_is_supported_without_claiming_query_coverage(tmp_path: Path) -> None:
    state = {
        "run_id": "legacy-proposal-run",
        "case_id": "EVAL-PROPOSAL",
        "mechanism_task_proposal": {
            "patient_id": "EVAL-PROPOSAL",
            "mechanism_id": "M6_2B_A1_GOF",
            "protocol_id": "VWF_A1_2B_GOF_LEGAN2023_V1",
            "hypothesis_rationale": "A detailed rationale that is long enough for the task contract.",
            "competing_hypotheses": ["M7_2M_A1_DISORDER", "M_UNKNOWN"],
            "decision_context": {
                "candidate_hypotheses": ["M6_2B_A1_GOF", "M7_2M_A1_DISORDER", "M_UNKNOWN"],
                "expected_information_gain": 0.4,
            },
        },
        "mechanism_compute_route": "async",
        "mechanism_compute_status": "awaiting_compute",
        "final_opinion": {"abstention": True},
    }
    row = evaluate_state(LoadedState(state, tmp_path / "proposal.json"))
    assert row["schema_valid"] is True
    # Legacy task proposals list M_UNKNOWN but carry no posterior probability,
    # so they cannot receive strict positive-retention credit.
    assert row["m_unknown_retained"] is False
    assert row["hypothesis_query_coverage"] == 0.0
    assert row["compute_requested"] is True
    assert row["compute_hit"] is False
    assert row["abstention"] is True


def test_replay_miss_is_not_counted_as_successful_replay(tmp_path: Path) -> None:
    state = complete_state()
    state["mechanism_compute_status"] = "replay_miss"
    state.pop("mechanism_fhir_bundle")

    row = evaluate_state(LoadedState(state, tmp_path / "replay-miss.json"))

    assert row["compute_hit"] is False
    assert row["compute_replayed"] is False


def test_summary_stratifies_routes_and_checks_paired_policy_invariance(
    tmp_path: Path,
) -> None:
    proposal = {
        "patient_id": "EVAL-TEST",
        "mechanism_id": "M6_2B_A1_GOF",
        "protocol_id": "VWF_A1_2B_GOF_LEGAN2023_V1",
    }
    replay_state = complete_state()
    replay_state["mechanism_task_proposal"] = deepcopy(proposal)
    skip_state = complete_state()
    skip_state["run_id"] = "run-skip"
    skip_state["mechanism_compute_route"] = "skip"
    skip_state["mechanism_compute_status"] = "deferred"
    skip_state["mechanism_task_proposal"] = deepcopy(proposal)
    skip_state.pop("mechanism_result")
    skip_state.pop("mechanism_fhir_bundle")

    rows = [
        evaluate_state(LoadedState(replay_state, tmp_path / "replay.json")),
        evaluate_state(LoadedState(skip_state, tmp_path / "skip.json")),
    ]
    summary = summarize(rows, voi_threshold=0.10)

    assert summary["case_count"] == 1
    assert summary["observation_count"] == 2
    assert summary["unique_case_count"] == 1
    assert set(summary["by_execution_route"]) == {"replay", "skip"}
    invariance = summary["paired_route_invariance"]
    assert invariance["paired_case_count"] == 1
    assert invariance["scientific_decision"]["rate"] == 1.0
    assert invariance["task_proposal"]["rate"] == 1.0

    rows[1]["scientific_compute_decision"] = {
        **rows[1]["scientific_compute_decision"],
        "expected_information_gain": 0.11,
    }
    mismatched = summarize(rows, voi_threshold=0.10)["paired_route_invariance"]
    assert mismatched["scientific_decision"]["rate"] == 0.0
    assert mismatched["scientific_decision"]["mismatch_case_ids"] == ["eval-test"]


def test_legacy_run_without_hypothesis_is_explicitly_invalid(tmp_path: Path) -> None:
    state = {
        "run_id": "old-run",
        "case": {"patient_id": "EVAL-OLD"},
        "acquisition_agent_log": [],
        "reasoning_agent_audit": {"validated_response": {"abstention": True}},
    }
    row = evaluate_state(LoadedState(state, tmp_path / "final_state.json"))
    assert row["hypothesis_present"] is False
    assert row["schema_valid"] is False
    assert row["schema_errors"] == ["mechanism_hypothesis_missing"]
    assert row["m_unknown_retained"] is None
    assert row["abstention"] is True


def test_loader_prefers_final_states_and_cli_writes_all_outputs(tmp_path: Path) -> None:
    run_root = tmp_path / "run"
    case_dir = run_root / "run_archive" / "run-1" / "cases" / "EVAL-TEST"
    case_dir.mkdir(parents=True)
    (case_dir / "final_state.json").write_text(
        json.dumps(complete_state()), encoding="utf-8"
    )
    # This summary would duplicate the same run/case if the loader mixed both sources.
    (run_root / "cases.jsonl").write_text(
        json.dumps({"run_id": "run-1", "case": {"patient_id": "EVAL-TEST"}}) + "\n",
        encoding="utf-8",
    )
    records = load_states([run_root])
    assert len(records) == 1
    assert "mechanism_hypotheses_initial" in records[0].state

    gold = tmp_path / "gold.jsonl"
    gold.write_text(
        json.dumps({"case_id": "EVAL-TEST", "acceptable_mechanisms": ["M6_2B_A1_GOF"]}) + "\n",
        encoding="utf-8",
    )
    output_dir = tmp_path / "evaluation"
    assert main(["--input", str(run_root), "--gold", str(gold), "--output-dir", str(output_dir)]) == 0
    assert (output_dir / "mechanism_policy_case_metrics.jsonl").is_file()
    assert (output_dir / "mechanism_policy_case_metrics.csv").is_file()
    summary = json.loads((output_dir / "mechanism_policy_summary.json").read_text(encoding="utf-8"))
    assert summary["case_count"] == 1
    assert summary["gold"]["annotated_cases"] == 1
    assert summary["gold"]["coverage"]["exact_match"] is True


@pytest.mark.parametrize(
    "annotation,error",
    [
        (
            {"case_id": "EVAL-TEST", "acceptable_mechanisms": []},
            "at least one acceptable mechanism",
        ),
        (
            {
                "case_id": "EVAL-TEST",
                "acceptable_mechanisms": ["M6_2B_A1_GOF"],
                "compute_expected": "false",
            },
            "must be a JSON boolean",
        ),
    ],
)
def test_gold_schema_is_strict(
    tmp_path: Path,
    annotation: dict,
    error: str,
) -> None:
    states = tmp_path / "cases.jsonl"
    states.write_text(json.dumps(complete_state()) + "\n", encoding="utf-8")
    gold = tmp_path / "gold.jsonl"
    gold.write_text(json.dumps(annotation) + "\n", encoding="utf-8")

    with pytest.raises(SystemExit, match=error):
        main(
            [
                "--input",
                str(states),
                "--gold",
                str(gold),
                "--output-dir",
                str(tmp_path / "out"),
            ]
        )


def test_gold_coverage_is_exact_by_default_and_audited_when_partial(
    tmp_path: Path,
) -> None:
    first = complete_state()
    second = complete_state()
    second["run_id"] = "run-2"
    second["case"]["patient_id"] = "EVAL-SECOND"
    states = tmp_path / "cases.jsonl"
    states.write_text(
        "\n".join(json.dumps(item) for item in (first, second)) + "\n",
        encoding="utf-8",
    )
    gold = tmp_path / "gold.jsonl"
    gold.write_text(
        json.dumps(
            {
                "case_id": "EVAL-TEST",
                "acceptable_mechanisms": ["M6_2B_A1_GOF"],
            }
        )
        + "\n",
        encoding="utf-8",
    )

    with pytest.raises(SystemExit, match="Gold coverage must exactly match"):
        main(
            [
                "--input",
                str(states),
                "--gold",
                str(gold),
                "--output-dir",
                str(tmp_path / "strict"),
            ]
        )

    output = tmp_path / "partial"
    assert main(
        [
            "--input",
            str(states),
            "--gold",
            str(gold),
            "--allow-partial-gold",
            "--output-dir",
            str(output),
        ]
    ) == 0
    summary = json.loads(
        (output / "mechanism_policy_summary.json").read_text(encoding="utf-8")
    )
    assert summary["gold"]["coverage"]["matched_unique_case_count"] == 1
    assert summary["gold"]["coverage"]["evaluated_case_coverage_rate"] == 0.5
    assert summary["gold"]["coverage"]["missing_evaluated_case_ids"] == [
        "eval-second"
    ]


def test_fail_on_invalid_schema_returns_two(tmp_path: Path) -> None:
    states = tmp_path / "cases.jsonl"
    states.write_text(
        json.dumps({"run_id": "old", "case": {"patient_id": "EVAL-OLD"}}) + "\n",
        encoding="utf-8",
    )
    result = main(
        [
            "--input",
            str(states),
            "--output-dir",
            str(tmp_path / "out"),
            "--fail-on-invalid-schema",
        ]
    )
    assert result == 2
