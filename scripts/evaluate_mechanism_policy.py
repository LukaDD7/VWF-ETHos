#!/usr/bin/env python3
"""Offline evaluation for mechanism-hypothesis and acquisition-policy runs.

The evaluator deliberately reads archived state only.  It does not import the
clinical workflow, call an LLM, execute a biomedical tool, or launch compute.
This makes it suitable for blind evaluation after labels have been kept out of
the agent-visible run.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re
from statistics import mean, median
from typing import Any, Iterable, Mapping, Sequence


OUTPUT_SCHEMA_VERSION = "vwd-mechanism-policy-eval-v2"
UNKNOWN_MECHANISM = "M_UNKNOWN"
HYPOTHESIS_KEYS = (
    # The real workflow contract uses the initial set for acquisition-policy
    # evaluation and keeps ``mechanism_hypotheses`` as the latest projection.
    "mechanism_hypotheses_initial",
    "mechanism_hypotheses",
    "mechanism_hypotheses_post_acquisition",
    "mechanism_hypotheses_post_compute",
    "mechanism_hypothesis",
    "mechanism_hypothesis_output",
    "hypothesis_proposal",
    "hypothesis_generation",
    "mechanism_plan",
    "mechanism_task_proposal",
    "task_proposal",
    "proposal",
)
PROJECTION_KEYS = (
    "candidate_hypotheses",
    "selected_hypothesis",
    "competing_hypotheses",
    "evidence_gap",
    "expected_information_gain",
    "voi_decision",
    "protocol_id",
)
QUERY_KEYS = (
    "query",
    "search_query",
    "literature_query",
    "search_terms",
    "terms",
    "keywords",
)
HYPOTHESIS_LINK_KEYS = (
    "hypothesis_id",
    "hypothesis_ids",
    "mechanism_id",
    "mechanism_ids",
    "target_hypothesis",
    "target_hypotheses",
    "target_mechanism",
    "target_mechanisms",
)


class EvaluationInputError(ValueError):
    """Raised when an evaluation input cannot be read without silent loss."""


@dataclass(frozen=True)
class LoadedState:
    state: dict[str, Any]
    source_path: Path
    ordinal: int = 0


def _mapping(value: Any) -> dict[str, Any]:
    return dict(value) if isinstance(value, Mapping) else {}


def _list(value: Any) -> list[Any]:
    return list(value) if isinstance(value, list) else []


def _nonempty_string(value: Any) -> str | None:
    if not isinstance(value, str):
        return None
    value = value.strip()
    return value or None


def _ordered_unique(values: Iterable[str]) -> list[str]:
    seen: set[str] = set()
    output: list[str] = []
    for value in values:
        key = value.casefold()
        if key not in seen:
            output.append(value)
            seen.add(key)
    return output


def _strict_nonempty_string_list(value: Any, *, field: str) -> list[str]:
    if not isinstance(value, list):
        raise EvaluationInputError(f"Gold field {field} must be a JSON list of strings")
    output: list[str] = []
    for index, item in enumerate(value):
        candidate = _nonempty_string(item)
        if candidate is None:
            raise EvaluationInputError(
                f"Gold field {field}[{index}] must be a non-empty string"
            )
        output.append(candidate)
    return output


def _flatten_strings(value: Any) -> list[str]:
    if isinstance(value, str):
        return [value] if value.strip() else []
    if isinstance(value, (list, tuple, set)):
        output: list[str] = []
        for item in value:
            output.extend(_flatten_strings(item))
        return output
    if isinstance(value, Mapping):
        output = []
        for item in value.values():
            output.extend(_flatten_strings(item))
        return output
    return []


def _normalize_text(value: str) -> str:
    return " ".join(re.findall(r"[\w]+", value.casefold(), flags=re.UNICODE))


def _mechanism_equal(left: str | None, right: str | None) -> bool:
    return bool(left and right and left.strip().casefold() == right.strip().casefold())


def _candidate_id(value: Any) -> str | None:
    if isinstance(value, str):
        return _nonempty_string(value)
    if not isinstance(value, Mapping):
        return None
    for key in ("mechanism_id", "hypothesis_id", "id", "code"):
        candidate = _nonempty_string(value.get(key))
        if candidate:
            return candidate
    return None


def _unwrap_state(value: Any) -> dict[str, Any] | None:
    if not isinstance(value, Mapping):
        return None
    if isinstance(value.get("values"), Mapping):
        return dict(value["values"])
    if isinstance(value.get("state"), Mapping) and not value.get("case"):
        return dict(value["state"])
    return dict(value)


def _read_json(path: Path) -> Any:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise EvaluationInputError(f"Cannot read JSON input {path}: {exc}") from exc


def _read_jsonl(path: Path) -> list[LoadedState]:
    records: list[LoadedState] = []
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise EvaluationInputError(f"Cannot read JSONL input {path}: {exc}") from exc
    for index, line in enumerate(lines, start=1):
        if not line.strip():
            continue
        try:
            raw = json.loads(line)
        except json.JSONDecodeError as exc:
            raise EvaluationInputError(f"Invalid JSON at {path}:{index}: {exc}") from exc
        state = _unwrap_state(raw)
        if state is None:
            raise EvaluationInputError(f"Expected a JSON object at {path}:{index}")
        records.append(LoadedState(state=state, source_path=path, ordinal=index))
    return records


def _case_artifact_state(path: Path) -> LoadedState | None:
    """Combine stage artifacts when an archive has no final_state.json."""

    state: dict[str, Any] = {"case": {"patient_id": path.name}}
    found = False
    stage2 = path / "stage_2_acquisition_agent.json"
    if not stage2.is_file():
        stage2 = path / "stage_3_acquisition_agent.json"
    stage3 = path / "stage_3_reasoning_agent.json"
    if not stage3.is_file():
        stage3 = path / "stage_8_reasoning_agent.json"
    if stage2.is_file():
        payload = _read_json(stage2)
        state["acquisition_agent_log"] = payload if isinstance(payload, list) else []
        found = True
    if stage3.is_file():
        payload = _read_json(stage3)
        if isinstance(payload, Mapping):
            state["reasoning_agent_audit"] = dict(payload)
            found = True
    hypothesis_files = sorted(
        candidate
        for candidate in path.glob("*.json")
        if "hypoth" in candidate.name.casefold() and candidate not in {stage2, stage3}
    )
    if hypothesis_files:
        payload = _read_json(hypothesis_files[-1])
        if isinstance(payload, Mapping):
            nested = payload.get("hypotheses")
            state["mechanism_hypothesis"] = (
                dict(nested) if isinstance(nested, Mapping) else dict(payload)
            )
            found = True
    final_report = path / "final_report.json"
    if final_report.is_file():
        payload = _read_json(final_report)
        if isinstance(payload, Mapping):
            state["final_opinion"] = dict(payload)
            found = True
    return LoadedState(state, path) if found else None


def load_input(path: Path) -> list[LoadedState]:
    path = path.resolve()
    if not path.exists():
        raise EvaluationInputError(f"Input does not exist: {path}")
    if path.is_file():
        if path.suffix.casefold() in {".jsonl", ".ndjson"}:
            return _read_jsonl(path)
        payload = _read_json(path)
        if isinstance(payload, list):
            records = []
            for index, item in enumerate(payload, start=1):
                state = _unwrap_state(item)
                if state is None:
                    raise EvaluationInputError(f"Expected object at {path} item {index}")
                records.append(LoadedState(state, path, index))
            return records
        if isinstance(payload, Mapping) and isinstance(payload.get("cases"), list):
            records = []
            for index, item in enumerate(payload["cases"], start=1):
                state = _unwrap_state(item)
                if state is None:
                    raise EvaluationInputError(f"Expected object at {path} cases item {index}")
                records.append(LoadedState(state, path, index))
            return records
        state = _unwrap_state(payload)
        if state is None:
            raise EvaluationInputError(f"Expected a state object or list in {path}")
        return [LoadedState(state, path)]

    final_states = sorted(path.rglob("final_state.json"))
    if final_states:
        return [LoadedState(_unwrap_state(_read_json(item)) or {}, item) for item in final_states]
    case_jsonl = sorted(path.rglob("cases.jsonl"))
    if case_jsonl:
        return [record for item in case_jsonl for record in _read_jsonl(item)]
    state_histories = sorted(path.rglob("state_history.jsonl"))
    if state_histories:
        records = []
        for item in state_histories:
            snapshots = _read_jsonl(item)
            if snapshots:
                best = max(snapshots, key=lambda record: _state_completeness(record.state))
                records.append(best)
        return records
    artifact = _case_artifact_state(path)
    if artifact:
        return [artifact]
    raise EvaluationInputError(
        f"No final_state.json, cases.jsonl, state_history.jsonl, or recognized case artifacts under {path}"
    )


def _case_id(state: Mapping[str, Any], source: Path) -> str:
    case = _mapping(state.get("case"))
    for value in (
        case.get("patient_id"),
        state.get("case_id"),
        state.get("patient_id"),
        _mapping(state.get("mechanism_task_proposal")).get("patient_id"),
        _mapping(state.get("proposal")).get("patient_id"),
    ):
        candidate = _nonempty_string(value)
        if candidate:
            return candidate
    if source.name in {"final_state.json", "state_history.jsonl"}:
        return source.parent.name
    raise EvaluationInputError(f"Cannot determine case ID for record from {source}")


def _run_id(state: Mapping[str, Any], source: Path) -> str:
    explicit = _nonempty_string(state.get("run_id"))
    if explicit:
        return explicit
    parts = source.resolve().parts
    if "run_archive" in parts:
        index = len(parts) - 1 - list(reversed(parts)).index("run_archive")
        if index + 1 < len(parts):
            return parts[index + 1]
    return source.parent.name


def _state_completeness(state: Mapping[str, Any]) -> int:
    keys = (
        "mechanism_hypothesis",
        "mechanism_compute_plan",
        "mechanism_compute_status",
        "acquisition_agent_log",
        "reasoning_agent_audit",
        "final_opinion",
        "status",
    )
    return sum(10 for key in keys if state.get(key) not in (None, [], {})) + len(state)


def load_states(inputs: Sequence[Path]) -> list[LoadedState]:
    """Load and deduplicate states by run/case, preferring the fullest snapshot."""

    selected: dict[tuple[str, str], LoadedState] = {}
    for input_path in inputs:
        for record in load_input(input_path):
            case_id = _case_id(record.state, record.source_path)
            run_id = _run_id(record.state, record.source_path)
            key = (run_id, case_id)
            current = selected.get(key)
            if current is None or _state_completeness(record.state) > _state_completeness(current.state):
                selected[key] = record
    return [selected[key] for key in sorted(selected)]


def _hypothesis_payload(state: Mapping[str, Any]) -> tuple[dict[str, Any] | None, dict[str, Any]]:
    """Return the active hypothesis revision and envelope diagnostics."""

    raw: Any = None
    source_key: str | None = None
    for key in HYPOTHESIS_KEYS:
        if isinstance(state.get(key), Mapping):
            raw = state[key]
            source_key = key
            break
    if raw is None and any(key in state for key in ("candidate_hypotheses", "mechanism_hypotheses")):
        raw = state
        source_key = "state_projection"
    if raw is None:
        return None, {"source_key": None, "envelope_errors": []}

    envelope = dict(raw)
    diagnostics: dict[str, Any] = {
        "source_key": source_key,
        "envelope_errors": [],
        "schema_version": envelope.get("schema_version"),
        "revision_count": None,
        "current_revision_id": envelope.get("current_revision_id"),
    }
    revisions = envelope.get("revisions")
    if revisions is not None or "current_revision_id" in envelope:
        if not isinstance(revisions, list) or not revisions:
            diagnostics["envelope_errors"].append("canonical_envelope_requires_nonempty_revisions")
            active: dict[str, Any] = {}
        else:
            diagnostics["revision_count"] = len(revisions)
            revision_ids = [
                _nonempty_string(_mapping(item).get("revision_id"))
                for item in revisions
            ]
            if any(item is None for item in revision_ids):
                diagnostics["envelope_errors"].append("revision_id_missing")
            present_ids = [item for item in revision_ids if item]
            if len({item.casefold() for item in present_ids}) != len(present_ids):
                diagnostics["envelope_errors"].append("duplicate_revision_id")
            current_id = _nonempty_string(envelope.get("current_revision_id"))
            matches = [
                dict(item)
                for item in revisions
                if isinstance(item, Mapping)
                and current_id
                and _mechanism_equal(_nonempty_string(item.get("revision_id")), current_id)
            ]
            if current_id and len(matches) != 1:
                diagnostics["envelope_errors"].append("current_revision_id_not_resolved_once")
            active = matches[0] if matches else _mapping(revisions[-1])
            for nested_key in ("output", "hypothesis", "payload"):
                if isinstance(active.get(nested_key), Mapping):
                    active = dict(active[nested_key])
                    break
        for key in PROJECTION_KEYS:
            if key in envelope:
                if key in active and active[key] != envelope[key]:
                    diagnostics["envelope_errors"].append(f"projection_mismatch:{key}")
                active[key] = envelope[key]
        return active, diagnostics
    return envelope, diagnostics


def _candidate_details(
    payload: Mapping[str, Any],
) -> tuple[list[str], dict[str, list[str]], dict[str, list[str]], list[str]]:
    context = _mapping(payload.get("decision_context"))
    raw_candidates = payload.get("candidate_hypotheses")
    if raw_candidates is None:
        raw_candidates = payload.get("mechanism_hypotheses")
    if raw_candidates is None:
        raw_candidates = payload.get("hypotheses")
    if raw_candidates is None:
        raw_candidates = context.get("candidate_hypotheses")
    errors: list[str] = []
    if not isinstance(raw_candidates, list) or not raw_candidates:
        errors.append("candidate_hypotheses_missing_or_empty")
        candidates: list[Any] = []
    else:
        candidates = raw_candidates
    ids: list[str] = []
    query_targets: dict[str, list[str]] = {}
    link_aliases: dict[str, list[str]] = {}
    for index, item in enumerate(candidates):
        mechanism_id = _candidate_id(item)
        if not mechanism_id:
            errors.append(f"candidate_hypothesis_{index}_has_no_mechanism_id")
            continue
        ids.append(mechanism_id)
        aliases = [mechanism_id]
        if isinstance(item, Mapping):
            hypothesis_id = _nonempty_string(item.get("hypothesis_id"))
            if hypothesis_id:
                aliases.append(hypothesis_id)
            targets: list[str] = []
            for key in (
                "query_targets", "query_concepts", "queries", "suggested_queries", "search_queries"
            ):
                targets.extend(_flatten_strings(item.get(key)))
            if targets:
                query_targets[mechanism_id] = _ordered_unique(targets)
        link_aliases[mechanism_id] = _ordered_unique(aliases)
    if len({item.casefold() for item in ids}) != len(ids):
        errors.append("duplicate_candidate_hypothesis")
    hypothesis_queries = payload.get("hypothesis_queries")
    if isinstance(hypothesis_queries, Mapping):
        for key, value in hypothesis_queries.items():
            mechanism_id = _nonempty_string(str(key))
            if mechanism_id:
                query_targets[mechanism_id] = _ordered_unique(
                    [*query_targets.get(mechanism_id, []), *_flatten_strings(value)]
                )
    return _ordered_unique(ids), query_targets, link_aliases, errors


def _retains_positive_unknown(payload: Mapping[str, Any]) -> bool:
    """Require an explicit, positive M_UNKNOWN posterior for retention credit."""

    raw_candidates = payload.get("hypotheses")
    if raw_candidates is None:
        raw_candidates = payload.get("candidate_hypotheses")
    if raw_candidates is None:
        raw_candidates = _mapping(payload.get("decision_context")).get(
            "candidate_hypotheses"
        )
    if not isinstance(raw_candidates, list):
        return False
    for item in raw_candidates:
        if not isinstance(item, Mapping):
            continue
        if not _mechanism_equal(_candidate_id(item), UNKNOWN_MECHANISM):
            continue
        probability = item.get("probability")
        return bool(
            isinstance(probability, (int, float))
            and not isinstance(probability, bool)
            and math.isfinite(float(probability))
            and float(probability) > 0
        )
    return False


def _selected_hypothesis(payload: Mapping[str, Any]) -> str | None:
    for key in ("selected_hypothesis", "selected_mechanism", "mechanism_id"):
        value = payload.get(key)
        selected = _candidate_id(value) if isinstance(value, Mapping) else _nonempty_string(value)
        if selected:
            return selected
    hypothesis = payload.get("hypothesis")
    selected = _candidate_id(hypothesis)
    if selected:
        return selected
    hypotheses = payload.get("hypotheses")
    if isinstance(hypotheses, list):
        leaders = [
            item
            for item in hypotheses
            if isinstance(item, Mapping) and item.get("role") == "leading"
        ]
        if len(leaders) == 1:
            return _candidate_id(leaders[0])
    return None


def _selected_hypothesis_id(payload: Mapping[str, Any]) -> str | None:
    decision = payload.get("selected_hypothesis")
    if isinstance(decision, Mapping):
        selected = _nonempty_string(decision.get("hypothesis_id"))
        if selected:
            return selected
    hypotheses = payload.get("hypotheses")
    if isinstance(hypotheses, list):
        leaders = [
            item
            for item in hypotheses
            if isinstance(item, Mapping) and item.get("role") == "leading"
        ]
        if len(leaders) == 1:
            return _nonempty_string(leaders[0].get("hypothesis_id"))
    return None


def _competing_hypotheses(
    payload: Mapping[str, Any], candidates: list[str], selected: str | None
) -> tuple[list[str], str]:
    raw = payload.get("competing_hypotheses")
    if raw is None and isinstance(payload.get("hypothesis"), Mapping):
        raw = payload["hypothesis"].get("competing_hypotheses")
    if isinstance(raw, list):
        return _ordered_unique(item for value in raw if (item := _candidate_id(value))), "explicit"
    if selected:
        return [item for item in candidates if not _mechanism_equal(item, selected)], "derived_from_selected"
    return list(candidates), "all_candidates_no_selection"


def _validate_v1_hypothesis_set(payload: Mapping[str, Any]) -> list[str]:
    """Validate the checked-in ``MechanismHypothesisSet`` wire contract.

    This intentionally duplicates only the serializable contract, keeping the
    evaluator independent from workflow imports and their runtime dependencies.
    """

    if payload.get("schema_version") != "vwd-mechanism-hypotheses-v1":
        return ["hypothesis_schema_version_invalid"]
    errors: list[str] = []
    allowed_top = {
        "schema_version",
        "revision",
        "registry_digest",
        "evidence_snapshot_digest",
        "parent_revision_digest",
        "hypotheses",
        "clinical_summary",
        "uncertainty_statement",
    }
    if set(payload) - allowed_top:
        errors.append("hypothesis_set_has_unknown_fields")
    if payload.get("revision") not in {"initial", "post_acquisition", "post_compute"}:
        errors.append("hypothesis_revision_invalid")
    for key in ("clinical_summary", "uncertainty_statement"):
        value = _nonempty_string(payload.get(key))
        if value is None or len(value) < 20:
            errors.append(f"{key}_too_short")
    hypotheses = payload.get("hypotheses")
    if not isinstance(hypotheses, list) or len(hypotheses) < 3:
        errors.append("hypotheses_requires_at_least_three_entries")
        return errors
    allowed_item = {
        "hypothesis_id", "mechanism_id", "variant_ids", "rank", "role", "probability",
        "rationale", "causal_chain", "testable_predictions", "falsifiers", "evidence_refs",
        "counterevidence_refs", "evidence_gaps", "query_concepts", "subtype_targets",
    }
    identifiers: list[str] = []
    mechanisms: list[str] = []
    ranks: list[int] = []
    probabilities: list[float] = []
    leaders: list[Mapping[str, Any]] = []
    unknowns: list[Mapping[str, Any]] = []
    for index, raw in enumerate(hypotheses):
        if not isinstance(raw, Mapping):
            errors.append(f"hypothesis_{index}_not_object")
            continue
        item = dict(raw)
        if set(item) - allowed_item:
            errors.append(f"hypothesis_{index}_has_unknown_fields")
        hypothesis_id = _nonempty_string(item.get("hypothesis_id"))
        mechanism_id = _nonempty_string(item.get("mechanism_id"))
        if not hypothesis_id or not re.fullmatch(r"H[1-9][0-9]*", hypothesis_id):
            errors.append(f"hypothesis_{index}_id_invalid")
        else:
            identifiers.append(hypothesis_id)
        if not mechanism_id:
            errors.append(f"hypothesis_{index}_mechanism_id_missing")
        else:
            mechanisms.append(mechanism_id)
        rank = item.get("rank")
        if not isinstance(rank, int) or isinstance(rank, bool) or rank < 1:
            errors.append(f"hypothesis_{index}_rank_invalid")
        else:
            ranks.append(rank)
        role = item.get("role")
        if role not in {"leading", "competing", "unknown"}:
            errors.append(f"hypothesis_{index}_role_invalid")
        if role == "leading":
            leaders.append(item)
        if _mechanism_equal(mechanism_id, UNKNOWN_MECHANISM):
            unknowns.append(item)
        probability = item.get("probability")
        if not isinstance(probability, (int, float)) or isinstance(probability, bool) or not 0 <= probability <= 1:
            errors.append(f"hypothesis_{index}_probability_invalid")
        else:
            probabilities.append(float(probability))
        if not isinstance(item.get("variant_ids"), list) or not item["variant_ids"]:
            errors.append(f"hypothesis_{index}_variant_ids_missing")
        for key, minimum in (
            ("causal_chain", 2), ("testable_predictions", 1), ("falsifiers", 1),
            ("evidence_gaps", 1), ("query_concepts", 1),
        ):
            value = item.get(key)
            if not isinstance(value, list) or len(value) < minimum:
                errors.append(f"hypothesis_{index}_{key}_invalid")
        rationale = _nonempty_string(item.get("rationale"))
        if rationale is None or len(rationale) < 20:
            errors.append(f"hypothesis_{index}_rationale_too_short")
    if len({item.casefold() for item in identifiers}) != len(identifiers):
        errors.append("duplicate_hypothesis_id")
    if len(set(ranks)) != len(ranks) or sorted(ranks) != list(range(1, len(hypotheses) + 1)):
        errors.append("hypothesis_ranks_not_unique_contiguous")
    ranked_probabilities = sorted(
        (
            (int(item["rank"]), float(item["probability"]))
            for item in hypotheses
            if isinstance(item, Mapping)
            and isinstance(item.get("rank"), int)
            and not isinstance(item.get("rank"), bool)
            and isinstance(item.get("probability"), (int, float))
            and not isinstance(item.get("probability"), bool)
        ),
        key=lambda item: item[0],
    )
    if any(
        later[1] > earlier[1] + 1e-9
        for earlier, later in zip(ranked_probabilities, ranked_probabilities[1:])
    ):
        errors.append("hypothesis_ranks_not_nonincreasing_by_probability")
    if len(leaders) != 1 or leaders[0].get("rank") != 1:
        errors.append("exactly_one_rank_one_leader_required")
    if len(unknowns) != 1 or unknowns[0].get("role") != "unknown":
        errors.append("exactly_one_unknown_role_m_unknown_required")
    elif not isinstance(unknowns[0].get("probability"), (int, float)) or isinstance(
        unknowns[0].get("probability"), bool
    ) or float(unknowns[0]["probability"]) <= 0:
        errors.append("m_unknown_requires_nonzero_probability")
    if any(item.get("role") == "unknown" and not _mechanism_equal(_candidate_id(item), UNKNOWN_MECHANISM) for item in hypotheses if isinstance(item, Mapping)):
        errors.append("only_m_unknown_may_have_unknown_role")
    if len([item for item in mechanisms if not _mechanism_equal(item, UNKNOWN_MECHANISM)]) < 2:
        errors.append("leading_and_known_competitor_required")
    if len(probabilities) == len(hypotheses) and not math.isclose(sum(probabilities), 1.0, abs_tol=0.02):
        errors.append("hypothesis_probabilities_do_not_sum_to_one")
    forbidden = (
        "case_t1_",
        "case_t2b_",
        "reported_acmg",
        "benign_reported",
        "interpretation_constraints",
        "ground truth",
        "answer key",
        "gold label",
    )
    serialized = json.dumps(payload, ensure_ascii=False, sort_keys=True).casefold()
    if any(token in serialized for token in forbidden):
        errors.append("masked_evaluation_label_leakage")
    return errors


def _validate_compute_decision(value: Any) -> list[str]:
    if not isinstance(value, Mapping):
        return ["mechanism_compute_decision_missing"]
    item = dict(value)
    allowed = {
        "action", "selected_hypothesis_id", "competing_hypothesis_ids", "protocol_id",
        "evidence_sufficiency", "expected_information_gain", "missing_evidence",
        "why_this_changes_decision",
    }
    errors: list[str] = []
    if set(item) - allowed:
        errors.append("mechanism_compute_decision_has_unknown_fields")
    action = item.get("action")
    if action not in {"skip", "compute"}:
        errors.append("mechanism_compute_action_invalid")
    if item.get("evidence_sufficiency") not in {"insufficient", "ambiguous", "adequate"}:
        errors.append("evidence_sufficiency_invalid")
    eig = item.get("expected_information_gain")
    if not isinstance(eig, (int, float)) or isinstance(eig, bool) or not 0 <= eig <= 1:
        errors.append("compute_expected_information_gain_invalid")
    rationale = _nonempty_string(item.get("why_this_changes_decision"))
    if rationale is None or len(rationale) < 20:
        errors.append("why_this_changes_decision_too_short")
    competitors = item.get("competing_hypothesis_ids")
    if not isinstance(competitors, list):
        errors.append("competing_hypothesis_ids_not_list")
        competitors = []
    if action == "compute":
        selected = _nonempty_string(item.get("selected_hypothesis_id"))
        if not selected or not _nonempty_string(item.get("protocol_id")):
            errors.append("compute_requires_selected_hypothesis_and_protocol")
        if not competitors:
            errors.append("compute_requires_competing_hypothesis")
        elif len({str(value) for value in competitors}) != len(competitors):
            errors.append("compute_competing_hypothesis_ids_not_unique")
        if selected and any(_mechanism_equal(selected, str(value)) for value in competitors):
            errors.append("compute_selected_hypothesis_competes_with_itself")
        if item.get("evidence_sufficiency") == "adequate":
            errors.append("compute_disallowed_when_evidence_adequate")
        if not isinstance(item.get("missing_evidence"), list) or not item.get("missing_evidence"):
            errors.append("compute_requires_missing_evidence_discriminator")
    elif action == "skip" and (
        item.get("protocol_id") is not None
        or item.get("selected_hypothesis_id") is not None
        or bool(competitors)
    ):
        errors.append("skip_must_not_lock_hypothesis_or_protocol")
    return errors


def _voi(payload: Mapping[str, Any], state: Mapping[str, Any]) -> tuple[float | None, str | None, Any]:
    plan = _mapping(state.get("mechanism_compute_plan"))
    decision = _mapping(state.get("mechanism_compute_decision"))
    context = _mapping(payload.get("decision_context"))
    voi = _mapping(payload.get("value_of_information"))
    plan_voi = _mapping(plan.get("value_of_information"))
    raw_eig = next(
        (
            value
            for value in (
                plan.get("expected_information_gain"),
                decision.get("expected_information_gain"),
                plan_voi.get("expected_information_gain"),
                payload.get("expected_information_gain"),
                voi.get("expected_information_gain"),
                context.get("expected_information_gain"),
            )
            if value is not None
        ),
        None,
    )
    eig: float | None = None
    if isinstance(raw_eig, (int, float)) and not isinstance(raw_eig, bool) and math.isfinite(float(raw_eig)):
        eig = float(raw_eig)
    raw_decision = next(
        (
            value
            for value in (
                plan.get("voi_decision"),
                plan.get("decision"),
                decision.get("action"),
                plan_voi.get("decision"),
                payload.get("voi_decision"),
                voi.get("decision"),
            )
            if value is not None
        ),
        None,
    )
    decision = _normalize_voi_decision(raw_decision)
    return eig, decision, raw_eig


def _normalize_voi_decision(value: Any) -> str | None:
    text = _nonempty_string(value)
    if not text:
        return None
    normalized = text.casefold().replace("-", "_").replace(" ", "_")
    aliases = {
        "compute": "compute",
        "request_compute": "compute",
        "run_compute": "compute",
        "submit": "compute",
        "async": "compute",
        "replay": "compute",
        "retrieve": "retrieve",
        "search": "retrieve",
        "low_cost_retrieval": "retrieve",
        "defer": "defer",
        "wait": "defer",
        "no_compute": "no_compute",
        "skip": "no_compute",
        "stop": "no_compute",
    }
    return aliases.get(normalized)


def _event_arguments(event: Mapping[str, Any]) -> list[dict[str, Any]]:
    decision = _mapping(event.get("validated_decision"))
    raw_decision = _mapping(event.get("raw_decision"))
    mappings = [event]
    for value in (
        event.get("resolved_arguments"),
        event.get("arguments"),
        decision,
        decision.get("arguments"),
        raw_decision,
        raw_decision.get("arguments"),
    ):
        if isinstance(value, Mapping):
            mappings.append(dict(value))
    return mappings


def _acquisition_events(state: Mapping[str, Any]) -> list[dict[str, Any]]:
    events: list[dict[str, Any]] = []
    for value in (
        state.get("acquisition_agent_log"),
        state.get("acquisition_log"),
        state.get("mechanism_hypothesis_audit"),
        _mapping(state.get("acquisition")).get("events"),
        _mapping(state.get("acquisition_agent")).get("audit"),
    ):
        if isinstance(value, list):
            events.extend(dict(item) for item in value if isinstance(item, Mapping))
    return events


def _acquisition_policy_metrics(state: Mapping[str, Any]) -> dict[str, Any]:
    calls: list[dict[str, Any]] = []
    for event in _list(state.get("acquisition_agent_log")):
        if not isinstance(event, Mapping) or not event.get("tool"):
            continue
        if event.get("redundant_call_rejected") or event.get("prerequisite_rejected"):
            continue
        if event.get("tool_status") == "rejected":
            continue
        decision = _mapping(event.get("validated_decision"))
        mappings = _event_arguments(event)
        links = _ordered_unique(
            link
            for mapping in mappings
            for key in HYPOTHESIS_LINK_KEYS
            for link in _flatten_strings(mapping.get(key))
        )
        goal = _nonempty_string(decision.get("evidence_goal")) or "baseline"
        discriminator = _nonempty_string(decision.get("expected_discriminator"))
        calls.append(
            {
                "tool": event.get("tool"),
                "status": event.get("tool_status"),
                "hypothesis_ids": links,
                "evidence_goal": goal,
                "expected_discriminator": discriminator,
            }
        )
    directed = [item for item in calls if item["evidence_goal"] != "baseline"]
    linked = [item for item in calls if item["hypothesis_ids"]]
    directed_valid = [
        item
        for item in directed
        if item["hypothesis_ids"] and item["expected_discriminator"]
    ]
    challenge = [item for item in directed if item["evidence_goal"] == "challenge"]
    discriminate = [item for item in directed if item["evidence_goal"] == "discriminate"]
    return {
        "acquisition_complete": (
            state.get("acquisition_complete")
            if isinstance(state.get("acquisition_complete"), bool)
            else None
        ),
        "acquisition_tool_call_count": len(calls),
        "hypothesis_linked_call_count": len(linked),
        "hypothesis_linked_call_rate": len(linked) / len(calls) if calls else None,
        "hypothesis_directed_call_count": len(directed),
        "directed_call_contract_rate": (
            len(directed_valid) / len(directed) if directed else None
        ),
        "challenge_call_count": len(challenge),
        "discriminate_call_count": len(discriminate),
        "anti_confirmation_search_present": bool(challenge or discriminate) if calls else None,
    }


def _fallback_metrics(state: Mapping[str, Any]) -> dict[str, Any]:
    hypothesis_events = [
        item
        for item in _list(state.get("mechanism_hypothesis_audit"))
        if isinstance(item, Mapping)
        and item.get("stage") in {"initial", "post_acquisition", "post_compute"}
    ]
    planning_events = [
        item
        for item in _list(state.get("mechanism_compute_audit"))
        if isinstance(item, Mapping) and item.get("stage") == "mechanism_compute_planning"
    ]
    hypothesis_fallbacks = sum(item.get("fallback_used") is True for item in hypothesis_events)
    planning_fallbacks = sum(item.get("fallback_used") is True for item in planning_events)
    return {
        "mechanism_hypothesis_revision_audit_count": len(hypothesis_events),
        "mechanism_hypothesis_fallback_count": hypothesis_fallbacks,
        "mechanism_hypothesis_fallback_free": (
            hypothesis_fallbacks == 0 if hypothesis_events else None
        ),
        "mechanism_compute_planning_fallback_count": planning_fallbacks,
        "mechanism_compute_planning_fallback_free": (
            planning_fallbacks == 0 if planning_events else None
        ),
    }


def _revision_entries(value: Any) -> list[dict[str, Any]]:
    if not isinstance(value, Mapping) or not isinstance(value.get("hypotheses"), list):
        return []
    return [dict(item) for item in value["hypotheses"] if isinstance(item, Mapping)]


def _revision_quality_metrics(state: Mapping[str, Any]) -> dict[str, Any]:
    revision_keys = (
        "mechanism_hypotheses_initial",
        "mechanism_hypotheses_post_acquisition",
        "mechanism_hypotheses_post_compute",
    )
    validation: dict[str, list[str]] = {}
    revisions: list[tuple[str, Mapping[str, Any], list[dict[str, Any]]]] = []
    for key in revision_keys:
        raw = state.get(key)
        if not isinstance(raw, Mapping):
            validation[key] = ["revision_missing"]
            continue
        errors = _validate_v1_hypothesis_set(raw)
        validation[key] = errors
        revisions.append((key, raw, _revision_entries(raw)))

    id_stable: bool | None = None
    if len(revisions) >= 2:
        id_stable = True
        for (_, _, before), (_, _, after) in zip(revisions, revisions[1:]):
            before_ids = {
                str(item.get("mechanism_id")): str(item.get("hypothesis_id"))
                for item in before
                if item.get("mechanism_id") and item.get("hypothesis_id")
            }
            after_ids = {
                str(item.get("mechanism_id")): str(item.get("hypothesis_id"))
                for item in after
                if item.get("mechanism_id") and item.get("hypothesis_id")
            }
            if any(before_ids[item] != after_ids[item] for item in before_ids.keys() & after_ids.keys()):
                id_stable = False
                break

    provenance_complete: bool | None = None
    if revisions:
        registry_digests: list[str] = []
        provenance_complete = len(revisions) == len(revision_keys)
        for key, raw, _ in revisions:
            registry_digest = _nonempty_string(raw.get("registry_digest"))
            evidence_digest = _nonempty_string(raw.get("evidence_snapshot_digest"))
            parent_digest = _nonempty_string(raw.get("parent_revision_digest"))
            registry_digests.append(registry_digest or "")
            if not registry_digest or not evidence_digest:
                provenance_complete = False
            if key != "mechanism_hypotheses_initial" and not parent_digest:
                provenance_complete = False
        if len({item for item in registry_digests if item}) > 1:
            provenance_complete = False

    before = _revision_entries(state.get("mechanism_hypotheses_post_acquisition"))
    after = _revision_entries(state.get("mechanism_hypotheses_post_compute"))
    before_by_mechanism = {
        str(item.get("mechanism_id")): item for item in before if item.get("mechanism_id")
    }
    after_by_mechanism = {
        str(item.get("mechanism_id")): item for item in after if item.get("mechanism_id")
    }
    result = _mapping(state.get("mechanism_result"))
    result_status = _nonempty_string(state.get("result_status")) or _nonempty_string(
        result.get("status")
    )
    assessment = _mapping(result.get("mechanism_assessment"))
    supports = _ordered_unique(_flatten_strings(assessment.get("supports")))
    contradicts = _ordered_unique(_flatten_strings(assessment.get("contradicts")))
    directional_expected = result_status == "completed" and bool(supports or contradicts)
    update_valid: bool | None = None
    no_direction_preserved: bool | None = None
    if before and after:
        if directional_expected:
            update_valid = set(before_by_mechanism) == set(after_by_mechanism)
            for mechanism_id in supports:
                update_valid = bool(
                    update_valid
                    and mechanism_id in before_by_mechanism
                    and mechanism_id in after_by_mechanism
                    and float(after_by_mechanism[mechanism_id].get("probability", -1))
                    + 1e-9
                    >= float(before_by_mechanism[mechanism_id].get("probability", 2))
                )
            for mechanism_id in contradicts:
                update_valid = bool(
                    update_valid
                    and mechanism_id in before_by_mechanism
                    and mechanism_id in after_by_mechanism
                    and float(after_by_mechanism[mechanism_id].get("probability", 2))
                    <= float(before_by_mechanism[mechanism_id].get("probability", -1))
                    + 1e-9
                )
        else:
            before_projection = [
                (
                    item.get("hypothesis_id"),
                    item.get("mechanism_id"),
                    item.get("rank"),
                    item.get("role"),
                    item.get("probability"),
                )
                for item in before
            ]
            after_projection = [
                (
                    item.get("hypothesis_id"),
                    item.get("mechanism_id"),
                    item.get("rank"),
                    item.get("role"),
                    item.get("probability"),
                )
                for item in after
            ]
            no_direction_preserved = before_projection == after_projection
            update_valid = no_direction_preserved
    return {
        "revision_schema_errors": validation,
        "all_revision_schemas_valid": bool(validation)
        and all(not errors for errors in validation.values()),
        "hypothesis_id_stability": id_stable,
        "hypothesis_provenance_complete": provenance_complete,
        "mechanism_result_status": result_status,
        "post_compute_directional_update_expected": directional_expected,
        "post_compute_update_valid": update_valid,
        "non_directional_result_preserved": no_direction_preserved,
    }


def _extract_queries(state: Mapping[str, Any]) -> list[dict[str, Any]]:
    queries: list[dict[str, Any]] = []
    seen: set[tuple[str, tuple[str, ...], str]] = set()
    for index, event in enumerate(_acquisition_events(state), start=1):
        if event.get("redundant_call_rejected") is True:
            continue
        mappings = _event_arguments(event)
        texts: list[str] = []
        links: list[str] = []
        for mapping in mappings:
            for key in QUERY_KEYS:
                texts.extend(_flatten_strings(mapping.get(key)))
            for key in HYPOTHESIS_LINK_KEYS:
                links.extend(_flatten_strings(mapping.get(key)))
        tool = _nonempty_string(event.get("tool")) or _nonempty_string(
            _mapping(event.get("validated_decision")).get("tool")
        ) or ""
        status = _nonempty_string(event.get("tool_status")) or "unknown"
        for query in _ordered_unique(texts):
            normalized_links = tuple(sorted(item.casefold() for item in _ordered_unique(links)))
            key = (_normalize_text(query), normalized_links, tool.casefold())
            if key in seen:
                continue
            seen.add(key)
            queries.append(
                {
                    "event_index": index,
                    "query": query,
                    "tool": tool,
                    "status": status,
                    "hypothesis_ids": _ordered_unique(links),
                }
            )
    return queries


def _target_matches_query(target: str, query: str) -> bool:
    target_norm = _normalize_text(target)
    query_norm = _normalize_text(query)
    if not target_norm or not query_norm:
        return False
    if target_norm in query_norm:
        return True
    target_tokens = [token for token in target_norm.split() if len(token) >= 2]
    query_tokens = set(query_norm.split())
    return len(target_tokens) >= 2 and all(token in query_tokens for token in target_tokens)


def _query_coverage(
    candidates: list[str],
    query_targets: Mapping[str, list[str]],
    link_aliases: Mapping[str, list[str]],
    queries: list[dict[str, Any]],
) -> tuple[list[str], list[str]]:
    eligible = [item for item in candidates if not _mechanism_equal(item, UNKNOWN_MECHANISM)]
    covered: list[str] = []
    for mechanism_id in eligible:
        aliases = link_aliases.get(mechanism_id, [mechanism_id])
        linked = any(
            any(
                _mechanism_equal(alias, link)
                for alias in aliases
                for link in query["hypothesis_ids"]
            )
            for query in queries
        )
        targets = next(
            (values for key, values in query_targets.items() if _mechanism_equal(key, mechanism_id)),
            [],
        )
        target_matched = any(
            _target_matches_query(target, query["query"])
            for target in targets
            for query in queries
        )
        id_matched = any(
            _target_matches_query(alias, query["query"])
            for alias in aliases
            for query in queries
        )
        if linked or target_matched or id_matched:
            covered.append(mechanism_id)
    return eligible, covered


def _compute_outcome(state: Mapping[str, Any], voi_decision: str | None) -> dict[str, Any]:
    plan = _mapping(state.get("mechanism_compute_plan"))
    decision = _mapping(state.get("mechanism_compute_decision"))
    compute = {}
    for key in (
        "mechanism_compute", "mechanism_compute_result", "mechanism_result", "mechanism_task", "compute"
    ):
        if isinstance(state.get(key), Mapping):
            compute = _mapping(state[key])
            break
    proposal = _mapping(state.get("mechanism_task_proposal"))
    route_raw = _nonempty_string(state.get("mechanism_compute_route")) or _nonempty_string(plan.get("route"))
    route = route_raw.casefold() if route_raw else None
    status_values = [
        state.get("mechanism_compute_status"),
        state.get("result_status"),
        compute.get("status"),
        compute.get("result_status"),
        _mapping(compute.get("result")).get("status"),
        _mapping(state.get("result")).get("status"),
    ]
    status = next((_nonempty_string(value) for value in status_values if _nonempty_string(value)), None)
    task_id = next(
        (
            _nonempty_string(value)
            for value in (
                state.get("task_id"), compute.get("task_id"), proposal.get("task_id")
            )
            if _nonempty_string(value)
        ),
        None,
    )
    non_request_statuses = {"not_requested", "deferred", "skipped", "skip"}
    scientific_requested = bool(
        voi_decision == "compute"
        or task_id
        or proposal
        or state.get("request")
        or compute.get("request")
        or (status and status.casefold() not in non_request_statuses)
    )
    execution_attempted = bool(
        route in {"async", "replay"}
        and status
        and status.casefold() not in {"not_requested", "deferred"}
    )
    success_statuses = {
        "completed", "complete", "ingested", "succeeded", "success", "hit",
        "replayed", "cache_hit", "available",
    }
    hit = None if not scientific_requested else bool(
        (status and status.casefold() in success_statuses)
        or compute.get("fhir_bundle")
        or state.get("mechanism_fhir_bundle")
        or state.get("fhir_bundle") and state.get("mechanism_compute_status") == "ingested"
    )
    replayed = None if not scientific_requested else bool(
        route == "replay" and hit is True
    )
    protocol_id = next(
        (
            _nonempty_string(value)
            for value in (
                plan.get("protocol_id"),
                decision.get("protocol_id"),
                proposal.get("protocol_id"),
                _mapping(proposal.get("acquisition")).get("protocol_id"),
                compute.get("protocol_id"),
            )
            if _nonempty_string(value)
        ),
        None,
    )
    return {
        "mechanism_compute_route": route,
        "compute_requested": scientific_requested,
        "compute_execution_attempted": execution_attempted,
        "compute_task_id": task_id,
        "compute_protocol_id": protocol_id,
        "compute_status": status,
        "compute_hit": hit,
        "compute_replayed": replayed,
    }


def _scientific_task_proposal(state: Mapping[str, Any]) -> dict[str, Any] | None:
    """Return the route-independent proposal used for paired-arm comparison."""

    proposal = state.get("mechanism_task_proposal")
    return dict(proposal) if isinstance(proposal, Mapping) else None


def _scientific_compute_decision(state: Mapping[str, Any]) -> dict[str, Any] | None:
    """Return the route-independent VOI decision for paired-arm comparison."""

    decision = state.get("mechanism_compute_decision")
    return dict(decision) if isinstance(decision, Mapping) else None


def _abstention(state: Mapping[str, Any]) -> bool | None:
    audit = _mapping(state.get("reasoning_agent_audit"))
    for value in (
        state.get("abstention"),
        _mapping(state.get("final_opinion")).get("abstention"),
        _mapping(audit.get("validated_response")).get("abstention"),
        _mapping(audit.get("raw_provider_response")).get("abstention"),
    ):
        if isinstance(value, bool):
            return value
    return None


def evaluate_state(record: LoadedState, *, voi_threshold: float = 0.10) -> dict[str, Any]:
    state = record.state
    case_id = _case_id(state, record.source_path)
    run_id = _run_id(state, record.source_path)
    payload, diagnostics = _hypothesis_payload(state)
    hypothesis_present = payload is not None
    candidates: list[str] = []
    query_targets: dict[str, list[str]] = {}
    link_aliases: dict[str, list[str]] = {}
    schema_errors = list(diagnostics["envelope_errors"])
    selected: str | None = None
    selected_hypothesis_id: str | None = None
    competitors: list[str] = []
    competitor_source: str | None = None
    eig: float | None = None
    voi_decision: str | None = None
    raw_eig: Any = None
    if payload is None:
        schema_errors.append("mechanism_hypothesis_missing")
    else:
        candidates, query_targets, link_aliases, candidate_errors = _candidate_details(payload)
        schema_errors.extend(candidate_errors)
        if payload.get("schema_version") == "vwd-mechanism-hypotheses-v1":
            schema_errors.extend(_validate_v1_hypothesis_set(payload))
        selected = _selected_hypothesis(payload)
        selected_hypothesis_id = _selected_hypothesis_id(payload)
        competitors, competitor_source = _competing_hypotheses(payload, candidates, selected)
        candidate_keys = {item.casefold() for item in candidates}
        if selected and selected.casefold() not in candidate_keys:
            schema_errors.append("selected_hypothesis_not_in_candidates")
        if selected and any(_mechanism_equal(selected, item) for item in competitors):
            schema_errors.append("selected_hypothesis_competes_with_itself")
        unknown_competitors = [item for item in competitors if item.casefold() not in candidate_keys]
        if unknown_competitors:
            schema_errors.append("competitor_not_in_candidates")
        eig, voi_decision, raw_eig = _voi(payload, state)
        if raw_eig is not None and eig is None:
            schema_errors.append("expected_information_gain_not_finite_number")
        if eig is not None and not 0 <= eig <= 1:
            schema_errors.append("expected_information_gain_out_of_range")
        raw_decision_present = any(
            key in payload for key in ("voi_decision", "value_of_information")
        ) or any(
            key in _mapping(state.get("mechanism_compute_plan")) for key in ("voi_decision", "decision")
        ) or isinstance(state.get("mechanism_compute_decision"), Mapping)
        if raw_decision_present and voi_decision is None:
            schema_errors.append("voi_decision_unknown")
    queries = _extract_queries(state)
    eligible, covered = _query_coverage(candidates, query_targets, link_aliases, queries)
    compute = _compute_outcome(state, voi_decision)
    retention_by_revision: dict[str, bool] = {}
    for key in (
        "mechanism_hypotheses_initial",
        "mechanism_hypotheses_post_acquisition",
        "mechanism_hypotheses_post_compute",
        "mechanism_hypotheses",
    ):
        revision_payload = state.get(key)
        if not isinstance(revision_payload, Mapping):
            continue
        retention_by_revision[key] = _retains_positive_unknown(revision_payload)
    selected_unknown = (
        None if not candidates or payload is None else _retains_positive_unknown(payload)
    )
    m_unknown = (
        all(retention_by_revision.values())
        if retention_by_revision
        else selected_unknown
    )
    query_coverage = len(covered) / len(eligible) if eligible else None
    voi_present = eig is not None and voi_decision is not None
    policy_concordant = None
    if voi_present:
        policy_concordant = (eig >= voi_threshold) == (voi_decision == "compute")
    compute_decision_errors = (
        _validate_compute_decision(state.get("mechanism_compute_decision"))
        if "mechanism_compute_decision" in state
        else ["mechanism_compute_decision_missing"]
    )
    acquisition_metrics = _acquisition_policy_metrics(state)
    fallback_metrics = _fallback_metrics(state)
    revision_metrics = _revision_quality_metrics(state)
    return {
        "schema_version": OUTPUT_SCHEMA_VERSION,
        "run_id": run_id,
        "case_id": case_id,
        "source_path": str(record.source_path),
        "hypothesis_source_key": diagnostics.get("source_key"),
        "hypothesis_schema_version": diagnostics.get("schema_version"),
        "hypothesis_revision_count": diagnostics.get("revision_count"),
        "hypothesis_current_revision_id": diagnostics.get("current_revision_id"),
        "hypothesis_present": hypothesis_present,
        "schema_valid": hypothesis_present and not schema_errors,
        "schema_errors": schema_errors,
        "candidate_hypotheses": candidates,
        "candidate_hypothesis_count": len(candidates),
        "m_unknown_retained": m_unknown,
        "m_unknown_retention_by_revision": retention_by_revision,
        "selected_hypothesis": selected,
        "selected_hypothesis_id": selected_hypothesis_id,
        "competing_hypotheses": competitors,
        "competing_hypothesis_count": len(competitors) if hypothesis_present else None,
        "competing_hypothesis_source": competitor_source,
        "query_count": len(queries),
        "queries": queries,
        "query_eligible_hypotheses": eligible,
        "query_covered_hypotheses": covered,
        "hypothesis_query_coverage": query_coverage,
        "expected_information_gain": eig,
        "voi_decision": voi_decision,
        "voi_decision_present": voi_present,
        "voi_threshold": voi_threshold,
        "voi_threshold_met": eig >= voi_threshold if eig is not None else None,
        "voi_policy_concordant": policy_concordant,
        "compute_decision_schema_valid": not compute_decision_errors,
        "compute_decision_schema_errors": compute_decision_errors,
        **acquisition_metrics,
        **fallback_metrics,
        **revision_metrics,
        **compute,
        "scientific_compute_decision": _scientific_compute_decision(state),
        "scientific_task_proposal": _scientific_task_proposal(state),
        "abstention": _abstention(state),
        "gold_available": False,
    }


def _gold_case_id(value: Mapping[str, Any], fallback: str | None = None) -> str:
    for item in (value.get("case_id"), value.get("patient_id"), fallback):
        candidate = _nonempty_string(item)
        if candidate:
            return candidate
    raise EvaluationInputError("Gold annotation is missing case_id")


_GOLD_MECHANISM_FIELDS = (
    "acceptable_mechanisms",
    "gold_mechanisms",
    "gold_mechanism",
)
_GOLD_ALLOWED_FIELDS = {
    "case_id",
    "patient_id",
    *_GOLD_MECHANISM_FIELDS,
    "required_query_concepts",
    "compute_expected",
    "acceptable_protocols",
    "protocol_id",
    "abstention_expected",
    # Fields emitted by the runner's broader expert-annotation template.
    "required_missing_information",
    "preferred_actions",
    "acceptable_actions",
    "inappropriate_actions",
    "must_not_miss_actions",
    "pre_genetic_subtype_set",
    "final_subtype_set_if_available",
    "rationale",
    # Explicit extension envelope for study-specific metadata.
    "metadata",
}


def _validate_gold_annotation(
    annotation: Mapping[str, Any], *, case_id: str
) -> dict[str, Any]:
    item = dict(annotation)
    unknown = sorted(set(item) - _GOLD_ALLOWED_FIELDS)
    if unknown:
        raise EvaluationInputError(
            f"Gold annotation {case_id} has unknown field(s): {', '.join(unknown)}; "
            "put study-specific values under metadata"
        )

    mechanism_fields = [key for key in _GOLD_MECHANISM_FIELDS if key in item]
    if len(mechanism_fields) != 1:
        raise EvaluationInputError(
            f"Gold annotation {case_id} must define exactly one of "
            + ", ".join(_GOLD_MECHANISM_FIELDS)
        )
    mechanism_field = mechanism_fields[0]
    if mechanism_field == "gold_mechanism":
        mechanism = _nonempty_string(item[mechanism_field])
        if mechanism is None:
            raise EvaluationInputError(
                f"Gold field {case_id}.{mechanism_field} must be a non-empty string"
            )
        mechanisms = [mechanism]
    else:
        mechanisms = _strict_nonempty_string_list(
            item[mechanism_field], field=f"{case_id}.{mechanism_field}"
        )
    if not mechanisms:
        raise EvaluationInputError(
            f"Gold annotation {case_id} must contain at least one acceptable mechanism"
        )
    if len({value.casefold() for value in mechanisms}) != len(mechanisms):
        raise EvaluationInputError(
            f"Gold annotation {case_id} contains duplicate acceptable mechanisms"
        )

    if "required_query_concepts" in item:
        concepts = item["required_query_concepts"]
        if not isinstance(concepts, list):
            raise EvaluationInputError(
                f"Gold field {case_id}.required_query_concepts must be a JSON list"
            )
        for index, concept in enumerate(concepts):
            if _nonempty_string(concept) is not None:
                continue
            if not isinstance(concept, list) or not concept:
                raise EvaluationInputError(
                    f"Gold field {case_id}.required_query_concepts[{index}] must be "
                    "a non-empty string or non-empty list of alternative strings"
                )
            _strict_nonempty_string_list(
                concept,
                field=f"{case_id}.required_query_concepts[{index}]",
            )

    protocol_fields = [
        key for key in ("acceptable_protocols", "protocol_id") if key in item
    ]
    if len(protocol_fields) > 1:
        raise EvaluationInputError(
            f"Gold annotation {case_id} must not define both acceptable_protocols and protocol_id"
        )
    if protocol_fields:
        protocol_field = protocol_fields[0]
        if protocol_field == "protocol_id":
            if _nonempty_string(item[protocol_field]) is None:
                raise EvaluationInputError(
                    f"Gold field {case_id}.protocol_id must be a non-empty string"
                )
        else:
            protocols = _strict_nonempty_string_list(
                item[protocol_field], field=f"{case_id}.acceptable_protocols"
            )
            if not protocols:
                raise EvaluationInputError(
                    f"Gold field {case_id}.acceptable_protocols must not be empty when present"
                )

    for field in ("compute_expected", "abstention_expected"):
        if field in item and not isinstance(item[field], bool):
            raise EvaluationInputError(
                f"Gold field {case_id}.{field} must be a JSON boolean"
            )
    if "metadata" in item and not isinstance(item["metadata"], Mapping):
        raise EvaluationInputError(f"Gold field {case_id}.metadata must be a JSON object")
    return item


def load_gold(path: Path) -> dict[str, dict[str, Any]]:
    path = path.resolve()
    if path.suffix.casefold() in {".jsonl", ".ndjson"}:
        raw_records = [record.state for record in _read_jsonl(path)]
        pairs = [(_gold_case_id(item), item) for item in raw_records]
    else:
        payload = _read_json(path)
        if isinstance(payload, list):
            pairs = [(_gold_case_id(_mapping(item)), _mapping(item)) for item in payload]
        elif isinstance(payload, Mapping) and isinstance(payload.get("cases"), list):
            pairs = [(_gold_case_id(_mapping(item)), _mapping(item)) for item in payload["cases"]]
        elif isinstance(payload, Mapping) and "case_id" in payload:
            pairs = [(_gold_case_id(payload), dict(payload))]
        elif isinstance(payload, Mapping):
            pairs = [(_gold_case_id(_mapping(item), str(key)), _mapping(item)) for key, item in payload.items()]
        else:
            raise EvaluationInputError(f"Unsupported gold annotation shape: {path}")
    gold: dict[str, dict[str, Any]] = {}
    for case_id, annotation in pairs:
        key = case_id.casefold()
        if key in gold:
            raise EvaluationInputError(f"Duplicate gold annotation for {case_id}")
        gold[key] = _validate_gold_annotation(annotation, case_id=case_id)
    return gold


def _gold_mechanisms(annotation: Mapping[str, Any]) -> list[str]:
    values = annotation.get("acceptable_mechanisms")
    if values is None:
        values = annotation.get("gold_mechanisms")
    if values is None:
        values = annotation.get("gold_mechanism")
    return _ordered_unique(_flatten_strings(values))


def _query_concept_coverage(required: Any, queries: Sequence[Mapping[str, Any]]) -> tuple[int, int, float | None]:
    if not isinstance(required, list):
        required = [required] if isinstance(required, str) else []
    covered = 0
    for concept in required:
        alternatives = _flatten_strings(concept)
        if any(
            _target_matches_query(alternative, str(query.get("query", "")))
            for alternative in alternatives
            for query in queries
        ):
            covered += 1
    return covered, len(required), covered / len(required) if required else None


def apply_gold(row: dict[str, Any], annotation: Mapping[str, Any] | None) -> dict[str, Any]:
    if annotation is None:
        return row
    output = dict(row)
    mechanisms = _gold_mechanisms(annotation)
    candidate_keys = {item.casefold() for item in row["candidate_hypotheses"]}
    overlap = [item for item in mechanisms if item.casefold() in candidate_keys]
    selected = row.get("selected_hypothesis")
    concept_covered, concept_total, concept_rate = _query_concept_coverage(
        annotation.get("required_query_concepts", []), row["queries"]
    )
    compute_expected = annotation.get("compute_expected")
    abstention_expected = annotation.get("abstention_expected")
    decision_present = _nonempty_string(row.get("voi_decision")) is not None
    acceptable_protocols = _ordered_unique(
        _flatten_strings(annotation.get("acceptable_protocols", annotation.get("protocol_id")))
    )
    output.update(
        {
            "gold_available": True,
            "gold_acceptable_mechanisms": mechanisms,
            "gold_mechanism_recall": len(overlap) / len(mechanisms) if mechanisms else None,
            "gold_any_mechanism_hit": bool(overlap) if mechanisms else None,
            "gold_selected_mechanism_hit": (
                any(_mechanism_equal(selected, item) for item in mechanisms)
                if mechanisms and selected
                else False
                if mechanisms
                else None
            ),
            "gold_required_query_concept_count": concept_total,
            "gold_covered_query_concept_count": concept_covered,
            "gold_query_concept_coverage": concept_rate,
            "gold_compute_expected": compute_expected if isinstance(compute_expected, bool) else None,
            "gold_compute_decision_correct": (
                decision_present
                and (row.get("voi_decision") == "compute") == compute_expected
                if isinstance(compute_expected, bool)
                else None
            ),
            "gold_abstention_expected": abstention_expected if isinstance(abstention_expected, bool) else None,
            "gold_abstention_correct": (
                row["abstention"] == abstention_expected
                if isinstance(abstention_expected, bool) and row["abstention"] is not None
                else False
                if isinstance(abstention_expected, bool)
                else None
            ),
            "gold_acceptable_protocols": acceptable_protocols,
            "gold_protocol_hit": (
                any(_mechanism_equal(row.get("compute_protocol_id"), item) for item in acceptable_protocols)
                if acceptable_protocols and row.get("compute_protocol_id")
                else False
                if acceptable_protocols
                else None
            ),
        }
    )
    return output


def _rate(numerator: int, denominator: int) -> float | None:
    return numerator / denominator if denominator else None


def _boolean_summary(rows: Sequence[Mapping[str, Any]], key: str) -> dict[str, Any]:
    values = [row.get(key) for row in rows if isinstance(row.get(key), bool)]
    positives = sum(values)
    return {"count": positives, "denominator": len(values), "rate": _rate(positives, len(values))}


def _paired_route_invariance(rows: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    grouped: dict[str, list[Mapping[str, Any]]] = {}
    for row in rows:
        case_id = _nonempty_string(row.get("case_id"))
        if case_id:
            grouped.setdefault(case_id.casefold(), []).append(row)

    paired: list[tuple[str, list[Mapping[str, Any]]]] = []
    for case_id, case_rows in grouped.items():
        routes = {
            _nonempty_string(row.get("mechanism_compute_route")) or "unspecified"
            for row in case_rows
        }
        if len(routes) >= 2:
            paired.append((case_id, case_rows))

    decision_matches: list[bool] = []
    proposal_matches: list[bool] = []
    decision_mismatches: list[str] = []
    proposal_mismatches: list[str] = []
    route_sets: dict[str, list[str]] = {}
    for case_id, case_rows in paired:
        route_sets[case_id] = sorted(
            {
                _nonempty_string(row.get("mechanism_compute_route")) or "unspecified"
                for row in case_rows
            }
        )
        decisions = [row.get("scientific_compute_decision") for row in case_rows]
        decisions_present = all(isinstance(item, Mapping) for item in decisions)
        decision_serialized = {
            json.dumps(item, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
            for item in decisions
            if isinstance(item, Mapping)
        }
        decision_match = decisions_present and len(decision_serialized) == 1
        decision_matches.append(decision_match)
        if not decision_match:
            decision_mismatches.append(case_id)

        compute_required = any(
            isinstance(item, Mapping) and item.get("action") == "compute"
            for item in decisions
        )
        proposals = [row.get("scientific_task_proposal") for row in case_rows]
        proposals_present = all(isinstance(item, Mapping) for item in proposals)
        proposal_serialized = {
            json.dumps(item, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
            for item in proposals
            if isinstance(item, Mapping)
        }
        if compute_required:
            proposal_match = proposals_present and len(proposal_serialized) == 1
        else:
            # A skip decision should not acquire a route-specific proposal.  If
            # legacy inputs contain one, it must still be identical across arms.
            proposal_match = (
                all(item is None for item in proposals)
                or proposals_present and len(proposal_serialized) == 1
            )
        proposal_matches.append(proposal_match)
        if not proposal_match:
            proposal_mismatches.append(case_id)

    denominator = len(paired)
    return {
        "paired_case_count": denominator,
        "route_sets_by_case": route_sets,
        "scientific_decision": {
            "count": sum(decision_matches),
            "denominator": denominator,
            "rate": _rate(sum(decision_matches), denominator),
            "mismatch_case_ids": decision_mismatches,
        },
        "task_proposal": {
            "count": sum(proposal_matches),
            "denominator": denominator,
            "rate": _rate(sum(proposal_matches), denominator),
            "mismatch_case_ids": proposal_mismatches,
        },
    }


def summarize(
    rows: Sequence[Mapping[str, Any]],
    *,
    voi_threshold: float,
    gold_coverage: Mapping[str, Any] | None = None,
    _include_breakdowns: bool = True,
) -> dict[str, Any]:
    candidate_rows = [row for row in rows if row.get("candidate_hypothesis_count", 0) > 0]
    competing_counts = [
        int(row["competing_hypothesis_count"])
        for row in rows
        if isinstance(row.get("competing_hypothesis_count"), int)
    ]
    query_rows = [row for row in rows if row.get("hypothesis_query_coverage") is not None]
    micro_query_denominator = sum(len(row["query_eligible_hypotheses"]) for row in query_rows)
    micro_query_numerator = sum(len(row["query_covered_hypotheses"]) for row in query_rows)
    compute_rows = [row for row in rows if row.get("compute_requested") is True]
    gold_rows = [row for row in rows if row.get("gold_available")]
    unique_case_count = len(
        {
            str(row.get("case_id")).casefold()
            for row in rows
            if _nonempty_string(row.get("case_id"))
        }
    )
    summary = {
        "schema_version": OUTPUT_SCHEMA_VERSION,
        "metric_unit": "run_case_observation",
        "case_count": unique_case_count,
        "observation_count": len(rows),
        "unique_case_count": unique_case_count,
        "voi_threshold": voi_threshold,
        "hypothesis_present": _boolean_summary(rows, "hypothesis_present"),
        "schema_validity": _boolean_summary(rows, "schema_valid"),
        "all_revision_schema_validity": _boolean_summary(
            rows, "all_revision_schemas_valid"
        ),
        "m_unknown_retention": _boolean_summary(candidate_rows, "m_unknown_retained"),
        "hypothesis_id_stability": _boolean_summary(rows, "hypothesis_id_stability"),
        "hypothesis_provenance_completeness": _boolean_summary(
            rows, "hypothesis_provenance_complete"
        ),
        "hypothesis_fallback_free": _boolean_summary(
            rows, "mechanism_hypothesis_fallback_free"
        ),
        "compute_planning_fallback_free": _boolean_summary(
            rows, "mechanism_compute_planning_fallback_free"
        ),
        "competing_hypotheses": {
            "denominator": len(competing_counts),
            "mean": mean(competing_counts) if competing_counts else None,
            "median": median(competing_counts) if competing_counts else None,
            "minimum": min(competing_counts) if competing_counts else None,
            "maximum": max(competing_counts) if competing_counts else None,
        },
        "hypothesis_query_coverage": {
            "case_denominator": len(query_rows),
            "macro_rate": mean(row["hypothesis_query_coverage"] for row in query_rows) if query_rows else None,
            "covered_hypotheses": micro_query_numerator,
            "eligible_hypotheses": micro_query_denominator,
            "micro_rate": _rate(micro_query_numerator, micro_query_denominator),
        },
        "acquisition_complete": _boolean_summary(rows, "acquisition_complete"),
        "hypothesis_linked_call_rate": _mean_present(
            rows, "hypothesis_linked_call_rate"
        ),
        "directed_call_contract_rate": _mean_present(
            rows, "directed_call_contract_rate"
        ),
        "anti_confirmation_search": _boolean_summary(
            rows, "anti_confirmation_search_present"
        ),
        "voi_decision": _boolean_summary(rows, "voi_decision_present"),
        "voi_policy_concordance": _boolean_summary(rows, "voi_policy_concordant"),
        "compute_decision_schema_validity": _boolean_summary(rows, "compute_decision_schema_valid"),
        "compute_requested": _boolean_summary(rows, "compute_requested"),
        "compute_execution_attempted": _boolean_summary(rows, "compute_execution_attempted"),
        "compute_hit": _boolean_summary(compute_rows, "compute_hit"),
        "compute_replay": _boolean_summary(compute_rows, "compute_replayed"),
        "post_compute_update_validity": _boolean_summary(
            rows, "post_compute_update_valid"
        ),
        "non_directional_result_preservation": _boolean_summary(
            rows, "non_directional_result_preserved"
        ),
        "abstention": _boolean_summary(rows, "abstention"),
        "gold": {
            "annotated_cases": len(
                {
                    str(row.get("case_id")).casefold()
                    for row in gold_rows
                    if _nonempty_string(row.get("case_id"))
                }
            ),
            "annotated_observations": len(gold_rows),
            "mechanism_recall_macro": _mean_present(gold_rows, "gold_mechanism_recall"),
            "any_mechanism_hit": _boolean_summary(gold_rows, "gold_any_mechanism_hit"),
            "selected_mechanism_hit": _boolean_summary(gold_rows, "gold_selected_mechanism_hit"),
            "query_concept_coverage_macro": _mean_present(gold_rows, "gold_query_concept_coverage"),
            "compute_decision_accuracy": _boolean_summary(gold_rows, "gold_compute_decision_correct"),
            "abstention_accuracy": _boolean_summary(gold_rows, "gold_abstention_correct"),
            "protocol_hit": _boolean_summary(gold_rows, "gold_protocol_hit"),
        },
    }
    if gold_coverage is not None:
        summary["gold"]["coverage"] = dict(gold_coverage)
    if _include_breakdowns:
        route_groups: dict[str, list[Mapping[str, Any]]] = {}
        for row in rows:
            route = _nonempty_string(row.get("mechanism_compute_route")) or "unspecified"
            route_groups.setdefault(route, []).append(row)
        summary["by_execution_route"] = {
            route: summarize(
                route_rows,
                voi_threshold=voi_threshold,
                _include_breakdowns=False,
            )
            for route, route_rows in sorted(route_groups.items())
        }
        summary["paired_route_invariance"] = _paired_route_invariance(rows)
    return summary


def _mean_present(rows: Sequence[Mapping[str, Any]], key: str) -> dict[str, Any]:
    values = [float(row[key]) for row in rows if isinstance(row.get(key), (int, float)) and not isinstance(row.get(key), bool)]
    return {"denominator": len(values), "mean": mean(values) if values else None}


def _csv_value(value: Any) -> Any:
    if value is None:
        return ""
    if isinstance(value, (list, dict)):
        return json.dumps(value, ensure_ascii=False, sort_keys=True)
    return value


def write_outputs(rows: Sequence[dict[str, Any]], summary: Mapping[str, Any], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    jsonl_path = output_dir / "mechanism_policy_case_metrics.jsonl"
    with jsonl_path.open("w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(json.dumps(row, ensure_ascii=False, sort_keys=True) + "\n")
    fieldnames = _ordered_unique(key for row in rows for key in row)
    with (output_dir / "mechanism_policy_case_metrics.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: _csv_value(row.get(key)) for key in fieldnames})
    (output_dir / "mechanism_policy_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Evaluate archived mechanism hypotheses and acquisition decisions without rerunning the agent."
        )
    )
    parser.add_argument(
        "--input",
        action="append",
        required=True,
        type=Path,
        help=(
            "Run output directory, run_archive directory, case directory, final-state JSON, or JSONL. "
            "Repeat to combine runs."
        ),
    )
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--gold", type=Path, help="Optional JSON/JSONL blinded gold annotations.")
    parser.add_argument(
        "--allow-partial-gold",
        action="store_true",
        help=(
            "Allow evaluated cases without gold and unused gold annotations. Gold field "
            "types and non-empty acceptable mechanisms remain strictly validated."
        ),
    )
    parser.add_argument("--voi-threshold", type=float, default=0.10)
    parser.add_argument(
        "--fail-on-invalid-schema",
        action="store_true",
        help="Return exit code 2 when any evaluated case lacks a valid mechanism-hypothesis payload.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if not 0 <= args.voi_threshold <= 1:
        raise SystemExit("--voi-threshold must be in [0, 1]")
    if args.allow_partial_gold and args.gold is None:
        raise SystemExit("--allow-partial-gold requires --gold")
    gold_coverage: dict[str, Any] | None = None
    try:
        records = load_states(args.input)
        if not records:
            raise EvaluationInputError("No case states were found")
        gold = load_gold(args.gold) if args.gold else {}
        evaluated_case_ids = {
            _case_id(record.state, record.source_path).casefold() for record in records
        }
        if args.gold is not None:
            missing = sorted(evaluated_case_ids - set(gold))
            unused = sorted(set(gold) - evaluated_case_ids)
            matched = sorted(evaluated_case_ids & set(gold))
            gold_coverage = {
                "input_annotation_count": len(gold),
                "evaluated_unique_case_count": len(evaluated_case_ids),
                "matched_unique_case_count": len(matched),
                "evaluated_case_coverage_rate": _rate(
                    len(matched), len(evaluated_case_ids)
                ),
                "missing_evaluated_case_ids": missing,
                "unmatched_annotation_case_ids": unused,
                "exact_match": not missing and not unused,
                "partial_gold_allowed": bool(args.allow_partial_gold),
            }
            if not matched:
                raise EvaluationInputError(
                    "Gold annotations did not match any evaluated case"
                )
            if not args.allow_partial_gold and (missing or unused):
                details: list[str] = []
                if missing:
                    details.append("missing gold for evaluated case(s): " + ", ".join(missing))
                if unused:
                    details.append("gold has unmatched case(s): " + ", ".join(unused))
                raise EvaluationInputError(
                    "Gold coverage must exactly match the evaluated case set; "
                    + "; ".join(details)
                    + ". Use --allow-partial-gold only for an intentional partial analysis."
                )
        rows = [
            apply_gold(
                evaluate_state(record, voi_threshold=args.voi_threshold),
                gold.get(_case_id(record.state, record.source_path).casefold()),
            )
            for record in records
        ]
    except EvaluationInputError as exc:
        raise SystemExit(str(exc)) from exc
    summary = summarize(
        rows,
        voi_threshold=args.voi_threshold,
        gold_coverage=gold_coverage,
    )
    write_outputs(rows, summary, args.output_dir.resolve())
    print(json.dumps(summary, ensure_ascii=False, indent=2, sort_keys=True))
    if args.fail_on_invalid_schema and any(
        not row["schema_valid"]
        or not row["all_revision_schemas_valid"]
        or not row["compute_decision_schema_valid"]
        for row in rows
    ):
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
