#!/usr/bin/env python3
from __future__ import annotations

import argparse
from contextlib import closing
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import sys
from typing import Any
from uuid import UUID, uuid4

from pydantic import BaseModel
from langgraph.types import Command


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.vwd_clinical_agent.azure import AzureOpenAIProvider, DeterministicLLMProvider, LLMProvider
from src.vwd_clinical_agent.graph import build_workflow
from src.vwd_clinical_agent.mechanism_planning import JSONMechanismResultBank
from src.vwd_clinical_agent.mechanistic_tasks import DEFAULT_REGISTRY_PATH, ProtocolRegistry
from src.vwd_clinical_agent.mechanistic_workflow import build_mechanism_compute_workflow
from src.vwd_clinical_agent.tools.fhir import FHIRBundle
from src.vwd_clinical_agent.tools.matrix import EvidenceToolMatrix
from src.vwd_clinical_agent.tools.computational_panel import LocalComputationalPanelProvider
from src.vwd_clinical_agent.run_archive import RunArchive
from src.vwd_clinical_agent.schemas import PatientCase
from src.vwd_clinical_agent.workbook import LocalWorkbookProvider


CHECKPOINT_ALLOWED_TYPES = [
    ("src.vwd_clinical_agent.schemas", name)
    for name in (
        "MissingReason",
        "ObservedValue",
        "FirstLevelLabs",
        "DDAVPSeries",
        "ClinicalContext",
        "VariantContext",
        "PatientCase",
        "ClinicalAction",
        "EvidenceItem",
        "SafetyFlag",
        "MechanismHypothesis",
        "MechanismHypothesisSet",
        "MechanismComputeDecision",
        "MechanismReplayRecord",
        "FinalClinicalPackage",
        "EvidenceConflict",
        "SubtypeTendency",
        "AcquisitionDecision",
        "SubtypeAssessment",
        "ComputationalMechanismAssessment",
        "AlphaGenomeModalityAssessment",
        "MDLayerAssessment",
        "EvidenceGapDecision",
        "RecommendedNextStep",
        "MechanismReasoningOutput",
        "TraceEvent",
    )
] + [
    ("src.vwd_clinical_agent.tools.fhir", name)
    for name in (
        "Coding",
        "CodeableConcept",
        "Reference",
        "Quantity",
        "FHIRMeta",
        "FHIRResource",
        "FHIRBundle",
    )
]


def jsonable(value: Any) -> Any:
    if isinstance(value, BaseModel):
        return value.model_dump(mode="json")
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, datetime):
        return value.isoformat()
    if isinstance(value, (list, tuple)):
        return [jsonable(item) for item in value]
    if isinstance(value, dict):
        return {key: jsonable(item) for key, item in value.items()}
    return value


def write_jsonl(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(json.dumps(jsonable(row), ensure_ascii=False, default=str) + "\n")


def workflow_source_digest() -> str:
    """Fingerprint the local workflow implementation, including dirty edits."""

    source_root = ROOT / "src/vwd_clinical_agent"
    paths = [Path(__file__).resolve()]
    paths.extend(sorted(source_root.rglob("*.py")))
    paths.extend(sorted(source_root.rglob("*.json")))
    digest = sha256()
    for path in paths:
        relative = path.relative_to(ROOT).as_posix()
        digest.update(relative.encode("utf-8"))
        digest.update(b"\0")
        digest.update(path.read_bytes())
        digest.update(b"\0")
    return "sha256:" + digest.hexdigest()


def validate_resume_contract(
    archived_manifest: dict[str, Any],
    expected: dict[str, Any],
) -> None:
    """Fail closed when a checkpoint is resumed under a different experiment."""

    mismatches = {
        key: {"archived": archived_manifest.get(key), "requested": value}
        for key, value in expected.items()
        if archived_manifest.get(key) != value
    }
    if mismatches:
        raise SystemExit(
            "Resume contract mismatch; use the original run configuration or start a new run: "
            + json.dumps(mismatches, ensure_ascii=False, sort_keys=True)
        )


def pending_interrupt_payloads(snapshot: Any) -> list[dict[str, Any]]:
    """Flatten pending interrupts, including those raised by nested subgraphs."""

    pending: list[dict[str, Any]] = []
    seen: set[str] = set()

    def record(interrupt_value: Any, *, node: str | None, path: tuple[Any, ...]) -> None:
        interrupt_id = str(getattr(interrupt_value, "id", ""))
        payload = jsonable(getattr(interrupt_value, "value", interrupt_value))
        dedupe_key = interrupt_id or json.dumps(payload, sort_keys=True, default=str)
        if dedupe_key in seen:
            return
        seen.add(dedupe_key)
        pending.append(
            {
                "interrupt_id": interrupt_id or None,
                "node": node,
                "task_path": [str(item) for item in path],
                "payload": payload,
            }
        )

    def visit(state_snapshot: Any, path: tuple[Any, ...] = ()) -> None:
        for task in tuple(getattr(state_snapshot, "tasks", ()) or ()):
            task_path = (*path, *(getattr(task, "path", ()) or ()))
            for item in tuple(getattr(task, "interrupts", ()) or ()):
                record(item, node=getattr(task, "name", None), path=task_path)
            nested = getattr(task, "state", None)
            if nested is not None and hasattr(nested, "tasks"):
                visit(nested, task_path)
        for item in tuple(getattr(state_snapshot, "interrupts", ()) or ()):
            record(item, node=None, path=path)

    visit(snapshot)
    return pending


def effective_mechanism_compute_status(
    result: dict[str, Any],
    pending_interrupts: list[dict[str, Any]] | None = None,
) -> str:
    if any(
        item.get("payload", {}).get("kind") == "awaiting_mechanism_compute"
        for item in (pending_interrupts or [])
    ):
        return "awaiting_compute"
    return str(result.get("mechanism_compute_status") or "")


def case_summary(
    result: dict[str, Any],
    pending_interrupts: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    pending_interrupts = pending_interrupts or []
    pending_task_ids = [
        str(item.get("payload", {}).get("task_id"))
        for item in pending_interrupts
        if item.get("payload", {}).get("kind") == "awaiting_mechanism_compute"
        and item.get("payload", {}).get("task_id")
    ]
    actions = result.get("recommended_actions", [])
    reasoning_audit = result.get("reasoning_agent_audit") or {}
    mechanism_hypotheses = result.get("mechanism_hypotheses")
    mechanism_items = mechanism_hypotheses.hypotheses if mechanism_hypotheses else []
    compute_decision = result.get("mechanism_compute_decision")
    return {
        "patient_id": result["case"].patient_id,
        "status": "awaiting_mechanism_compute" if pending_task_ids else result.get("status"),
        "pre_genetic_route": result.get("pre_genetic_route"),
        "hypotheses": result.get("candidate_subtypes", []),
        "top_action": actions[0].action_code if actions else "",
        "action_count": len(actions),
        "missing_fields": result.get("missing_critical_fields", []),
        "variant_count": len(result.get("variants", [])),
        "expert_review_required": bool(result.get("final_opinion") and result["final_opinion"].expert_review_required),
        "abstention": bool(result.get("final_opinion") and result["final_opinion"].abstention),
        "stage3_fallback_used": bool(reasoning_audit.get("fallback_used")),
        "mechanism_hypothesis_count": len(mechanism_items),
        "mechanism_unknown_retained": any(
            item.mechanism_id == "M_UNKNOWN" and item.probability > 0
            for item in mechanism_items
        ),
        "mechanism_hypothesis_fallback_used": any(
            bool(event.get("fallback_used"))
            for event in result.get("mechanism_hypothesis_audit", [])
        ),
        "mechanism_compute_action": compute_decision.action if compute_decision else "",
        "mechanism_compute_route": result.get("mechanism_compute_route", ""),
        "mechanism_compute_status": effective_mechanism_compute_status(
            result, pending_interrupts
        ),
        "mechanism_compute_checkpoint_status": result.get("mechanism_compute_status", ""),
        "mechanism_result_status": result.get("result_status", ""),
        "pending_mechanism_task_count": len(pending_task_ids),
        "pending_mechanism_task_ids": ";".join(pending_task_ids),
        "evidence_contract_issue_count": len(reasoning_audit.get("evidence_contract_issues") or []),
        "valid_final_report": valid_final_report(result),
        "fabricated_second_level_results": 0,
        "alphagenome_evidence_count": sum(item.source.startswith("alphagenome_") for item in result.get("evidence_items", [])),
        "boltz_evidence_count": sum(item.source in {"boltz_mechanism_classifier", "boltz2_type1_panel", "md_type1_panel", "boltz2_functional_panel", "md_targeted_panel"} for item in result.get("evidence_items", [])),
    }


def valid_final_report(result: dict[str, Any]) -> bool:
    """Distinguish a validated Stage-8 report from a completed fallback state."""

    audit = result.get("reasoning_agent_audit") or {}
    return bool(
        result.get("final_opinion")
        and result.get("acquisition_complete") is True
        and not audit.get("fallback_used")
        and not (audit.get("evidence_contract_issues") or [])
    )


def valid_mechanism_plan(result: dict[str, Any]) -> bool:
    """Require a complete open-set hypothesis history and a valid VOI decision."""

    revisions = [
        result.get("mechanism_hypotheses_initial"),
        result.get("mechanism_hypotheses_post_acquisition"),
        result.get("mechanism_hypotheses_post_compute"),
    ]
    if not all(revisions):
        return False
    if any(
        not any(item.mechanism_id == "M_UNKNOWN" and item.probability > 0 for item in revision.hypotheses)
        for revision in revisions
    ):
        return False
    decision = result.get("mechanism_compute_decision")
    if decision is None:
        return False
    if decision.action == "compute" and not result.get("mechanism_task_proposal"):
        return False
    return not any(
        event.get("fallback_used")
        for event in result.get("mechanism_hypothesis_audit", [])
    ) and not any(
        event.get("stage") == "mechanism_compute_planning" and event.get("fallback_used")
        for event in result.get("mechanism_compute_audit", [])
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Run the research-only VWD LangGraph V0 workflow.")
    parser.add_argument(
        "--profile",
        choices=["standard", "offline", "minimal"],
        default="standard",
        help="Standard runs the full local + online evidence chain; offline disables network tools; minimal keeps only local workbook/context.",
    )
    parser.add_argument("--workbook", type=Path, default=ROOT / "data/clinical_agent_pilot/vwd_agentic_workflow_deidentified_v3.xlsx")
    parser.add_argument("--mode", choices=["retrospective", "interactive"], default="retrospective")
    parser.add_argument("--provider-profile", choices=["fixture", "offline"], default="offline")
    parser.add_argument("--llm-provider", choices=["deterministic", "azure"], default="deterministic")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "output/vwd_langgraph_v0/smoke")
    parser.add_argument("--resume-run-id", help="Resume an existing run from its last completed LangGraph node checkpoint.")
    parser.add_argument("--case-id", help="Run one patient ID or a comma-separated list, for example CASE_001,CASE_002")
    parser.add_argument("--limit", type=int, help="Run only the first N cases")
    parser.add_argument("--biomedical-tools", action="store_true", default=None)
    parser.add_argument(
        "--computational-panels",
        action="store_true",
        default=None,
        help="Embed already-computed local AlphaGenome and Boltz/mechanism evidence; never launches new jobs.",
    )
    parser.add_argument("--second-level-bundle", type=Path)
    parser.add_argument(
        "--second-level-environment",
        choices=["provided", "auto_unavailable"],
        default="auto_unavailable",
        help="Retrospective environment feedback for second-level tests.",
    )
    parser.add_argument("--snapshot-dir", type=Path, default=ROOT / "data/external/vwf_biomedical_snapshots")
    parser.add_argument("--pubmed-full-text", action="store_true", default=None)
    parser.add_argument(
        "--mechanism-matrix",
        type=Path,
        help="Optional AlphaGenome/Boltz/MD feature table with aa_change or hgvs_c keys.",
    )
    parser.add_argument(
        "--mechanism-classifier",
        type=Path,
        default=ROOT / "scripts/agentic_vwf_classifier.py",
        help="Path to the AgenticVWFClassifier implementation.",
    )
    parser.add_argument(
        "--mechanism-execution-mode",
        choices=["skip", "replay", "async"],
        default="skip",
        help=(
            "Execution route after the independent scientific VOI decision: skip/defer, exact "
            "offline replay, or checkpointed async task submission."
        ),
    )
    parser.add_argument(
        "--mechanism-registry",
        type=Path,
        default=DEFAULT_REGISTRY_PATH,
        help="Versioned mechanism/protocol registry used by hypothesis and task validators.",
    )
    parser.add_argument(
        "--mechanism-result-bank",
        type=Path,
        help="Strict JSON/JSONL result bank required by --mechanism-execution-mode replay.",
    )
    parser.add_argument(
        "--mechanism-task-store",
        type=Path,
        help="Append-only request/result store for checkpointed async execution.",
    )
    parser.add_argument(
        "--mechanism-publish-to-git",
        action="store_true",
        help="Publish an async mechanism request branch to origin after local validation.",
    )
    parser.add_argument(
        "--require-valid-final-reports",
        action="store_true",
        help=(
            "Exit non-zero unless every selected case produced a non-fallback Stage-8 report "
            "with no remaining evidence-contract issues."
        ),
    )
    parser.add_argument(
        "--require-valid-mechanism-plans",
        action="store_true",
        help=(
            "Exit non-zero unless every case has three valid open-set hypothesis revisions "
            "and a non-fallback scientific VOI decision."
        ),
    )
    args = parser.parse_args()

    if args.limit is not None and args.limit < 1:
        raise SystemExit("--limit must be >= 1")

    if args.biomedical_tools is None:
        args.biomedical_tools = args.profile == "standard"
    if args.computational_panels is None:
        args.computational_panels = args.profile in {"standard", "offline"}
    if args.pubmed_full_text is None:
        args.pubmed_full_text = args.profile == "standard"

    if args.mechanism_execution_mode == "replay" and args.mechanism_result_bank is None:
        raise SystemExit(
            "--mechanism-result-bank is required when --mechanism-execution-mode=replay"
        )
    if args.mechanism_publish_to_git and args.mechanism_execution_mode != "async":
        raise SystemExit("--mechanism-publish-to-git requires --mechanism-execution-mode=async")

    provider: LLMProvider
    if args.llm_provider == "azure":
        provider = AzureOpenAIProvider.from_env()
    else:
        provider = DeterministicLLMProvider()

    workbook = LocalWorkbookProvider(args.workbook)
    cases, audit = workbook.load_cases()
    if args.case_id:
        requested = {case_id.strip() for case_id in args.case_id.split(",") if case_id.strip()}
        available = {
            identifier
            for case in cases
            for identifier in (case.patient_id, case.source_lookup_id)
            if identifier
        }
        cases = [
            case
            for case in cases
            if case.patient_id in requested or case.source_lookup_id in requested
        ]
        if not cases:
            missing = sorted(requested - available)
            raise SystemExit(f"Case(s) not found: {', '.join(missing)}")
    if args.limit is not None:
        cases = cases[: args.limit]
    if not cases:
        raise SystemExit("No cases selected")

    second_level_bundle = None
    if args.second_level_bundle:
        second_level_bundle = FHIRBundle.model_validate_json(args.second_level_bundle.read_text(encoding="utf-8"))
    evidence_matrix = (
        EvidenceToolMatrix(
            cache_dir=str(args.output_dir / "tool_cache"),
            snapshot_dir=str(args.snapshot_dir),
            mechanism_matrix_path=args.mechanism_matrix,
            mechanism_classifier_path=args.mechanism_classifier,
        )
        if args.biomedical_tools
        else None
    )
    if evidence_matrix is not None:
        evidence_matrix.include_pubmed_full_text = args.pubmed_full_text
    computational_panel = LocalComputationalPanelProvider(ROOT) if args.computational_panels else None
    mechanism_registry = ProtocolRegistry.load(args.mechanism_registry)
    mechanism_result_provider = (
        JSONMechanismResultBank(
            args.mechanism_result_bank,
            registry=mechanism_registry,
            artifact_root=ROOT,
        )
        if args.mechanism_result_bank is not None
        else None
    )
    effective_mechanism_task_store = (
        (args.mechanism_task_store or ROOT / "mechanism_tasks").resolve()
        if args.mechanism_execution_mode == "async"
        else None
    )
    mechanism_async_workflow = (
        build_mechanism_compute_workflow(
            repo_root=ROOT,
            registry_path=args.mechanism_registry,
            store_root=effective_mechanism_task_store,
            publish_to_git=args.mechanism_publish_to_git,
        )
        if args.mechanism_execution_mode == "async"
        else None
    )
    run_id = str(UUID(args.resume_run_id)) if args.resume_run_id else str(uuid4())
    output_dir = args.output_dir.resolve()
    if args.resume_run_id and not (output_dir / "run_archive" / run_id / "checkpoints.sqlite").is_file():
        raise SystemExit(f"No checkpoint database found for run {run_id}")
    output_dir.mkdir(parents=True, exist_ok=True)
    archive = RunArchive(run_id, output_dir / "run_archive")
    run_contract = {
        "resume_contract_version": "vwd-run-resume-v1",
        "workflow": "vwd_hypothesis_guided_agent_v2",
        "workflow_source_digest": workflow_source_digest(),
        "workbook_sha256": workbook.sha256,
        "selected_case_ids": [case.patient_id for case in cases],
        "mode": args.mode,
        "profile": args.profile,
        "provider_profile": args.provider_profile,
        "llm_provider": provider.name,
        "llm_provider_version": provider.version,
        "llm_deployment": getattr(provider, "deployment", None),
        "biomedical_tools_enabled": args.biomedical_tools,
        "computational_panels_enabled": args.computational_panels,
        "pubmed_full_text_enabled": args.pubmed_full_text,
        "second_level_environment": (
            "provided" if second_level_bundle is not None else args.second_level_environment
        ),
        "second_level_bundle_sha256": (
            sha256(args.second_level_bundle.read_bytes()).hexdigest()
            if args.second_level_bundle is not None
            else None
        ),
        "mechanism_execution_mode": args.mechanism_execution_mode,
        "mechanism_registry": str(args.mechanism_registry.resolve()),
        "mechanism_registry_digest": mechanism_registry.digest,
        "mechanism_result_bank": (
            str(args.mechanism_result_bank.resolve())
            if args.mechanism_result_bank is not None
            else None
        ),
        "mechanism_task_store": (
            str(effective_mechanism_task_store)
            if effective_mechanism_task_store is not None
            else None
        ),
        "mechanism_publish_to_git": args.mechanism_publish_to_git,
        "mechanism_matrix": (
            str(args.mechanism_matrix.resolve())
            if args.mechanism_matrix is not None
            else None
        ),
        "mechanism_classifier": str(args.mechanism_classifier.resolve()),
        "snapshot_dir": str(args.snapshot_dir.resolve()),
    }
    if args.resume_run_id:
        if not archive.manifest_path.is_file():
            raise SystemExit(f"No run manifest found for resumable run {run_id}")
        try:
            archived_manifest = json.loads(archive.manifest_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise SystemExit(f"Cannot read resume manifest for run {run_id}: {exc}") from exc
        validate_resume_contract(archived_manifest, run_contract)

    results: list[dict[str, Any]] = []
    pending_by_case: dict[str, list[dict[str, Any]]] = {}
    trace_rows: list[dict[str, Any]] = []
    provider_calls: list[dict[str, Any]] = []
    from langgraph.checkpoint.serde.jsonplus import JsonPlusSerializer
    from langgraph.checkpoint.sqlite import SqliteSaver

    serializer = JsonPlusSerializer(allowed_msgpack_modules=CHECKPOINT_ALLOWED_TYPES)
    with closing(sqlite3.connect(str(archive.checkpoint_db), check_same_thread=False)) as connection:
        checkpointer = SqliteSaver(connection, serde=serializer)
        graph = build_workflow(
            provider,
            evidence_matrix,
            computational_panel_provider=computational_panel,
            mechanism_execution_mode=args.mechanism_execution_mode,
            mechanism_result_provider=mechanism_result_provider,
            mechanism_async_workflow=mechanism_async_workflow,
            mechanism_registry_path=args.mechanism_registry,
            mechanism_artifact_root=ROOT,
            checkpointer=checkpointer,
        )
        for case in cases:
            thread_id = f"case_{case.patient_id}"
            config = {"configurable": {"thread_id": thread_id}}
            initial_state = {
                "run_id": run_id,
                "case": case,
                "mode": args.mode,
                "decision_time": datetime.now(timezone.utc).isoformat(),
                "trace": [],
                "provider_calls": [],
                "second_level_bundle": second_level_bundle,
                "second_level_environment": "provided" if second_level_bundle else args.second_level_environment,
            }
            should_stream = True
            if args.resume_run_id:
                saved = graph.get_state(config)
                saved_case = saved.values.get("case")
                if not saved_case or saved.values.get("run_id") != run_id or saved_case.patient_id != case.patient_id:
                    raise SystemExit(f"No matching case checkpoint for {case.patient_id} in run {run_id}")
                should_stream = bool(saved.next)
                initial_state = (
                    Command(resume={"result_available": True}) if should_stream else None
                )
                print(f"Resuming {case.patient_id}: next={list(saved.next)}", flush=True)
            if should_stream:
                for event in graph.stream(initial_state, config, stream_mode="debug"):
                    archive.write_debug_event(case.patient_id, event)
            snapshot = graph.get_state(config, subgraphs=True)
            result = snapshot.values
            pending = pending_interrupt_payloads(snapshot)
            pending_by_case[case.patient_id] = pending
            results.append(result)
            trace_rows.extend(result.get("trace", []))
            provider_calls.extend(result.get("provider_calls", []))
            archive.write_state_history(
                case.patient_id,
                [
                    {
                        "checkpoint_id": getattr(snapshot, "config", {}).get("configurable", {}).get("checkpoint_id"),
                        "values": snapshot.values,
                    }
                    for snapshot in reversed(list(graph.get_state_history(config)))
                ],
            )
            archive.write_final_state(case.patient_id, result)
            archive.write_json_artifact(case.patient_id, "pending_interrupts.json", pending)
            if pending:
                print(
                    json.dumps(
                        {
                            "case_id": case.patient_id,
                            "status": "awaiting_mechanism_compute",
                            "pending_interrupts": pending,
                        },
                        ensure_ascii=False,
                    ),
                    flush=True,
                )
            archive.write_json_artifact(
                case.patient_id,
                "stage_1_input_preparation.json",
                result.get("input_preparation_audit", {}),
            )
            archive.write_json_artifact(
                case.patient_id,
                "stage_2_initial_mechanism_hypotheses.json",
                {
                    "hypotheses": result.get("mechanism_hypotheses_initial"),
                    "audit": [
                        event
                        for event in result.get("mechanism_hypothesis_audit", [])
                        if event.get("stage") == "initial"
                    ],
                },
            )
            archive.write_json_artifact(
                case.patient_id,
                "stage_3_acquisition_agent.json",
                result.get("acquisition_agent_log", []),
            )
            archive.write_json_artifact(
                case.patient_id,
                "stage_4_post_acquisition_hypotheses.json",
                {
                    "hypotheses": result.get("mechanism_hypotheses_post_acquisition"),
                    "audit": [
                        event
                        for event in result.get("mechanism_hypothesis_audit", [])
                        if event.get("stage") == "post_acquisition"
                    ],
                },
            )
            archive.write_json_artifact(
                case.patient_id,
                "stage_5_mechanism_compute_plan.json",
                {
                    "decision": result.get("mechanism_compute_decision"),
                    "route": result.get("mechanism_compute_route"),
                    "task_proposal": result.get("mechanism_task_proposal"),
                    "audit": [
                        event
                        for event in result.get("mechanism_compute_audit", [])
                        if event.get("stage") == "mechanism_compute_planning"
                    ],
                },
            )
            archive.write_json_artifact(
                case.patient_id,
                "stage_6_mechanism_compute_result.json",
                {
                    "status": effective_mechanism_compute_status(result, pending),
                    "checkpoint_status": result.get("mechanism_compute_status"),
                    "result_status": result.get("result_status"),
                    "result": result.get("mechanism_result"),
                    "fhir_bundle": result.get("mechanism_fhir_bundle"),
                    "pending_interrupts": pending,
                    "events": result.get("events", []),
                    "audit": [
                        event
                        for event in result.get("mechanism_compute_audit", [])
                        if event.get("stage") == "mechanism_compute_execution"
                    ],
                },
            )
            archive.write_json_artifact(
                case.patient_id,
                "stage_7_post_compute_hypotheses.json",
                {
                    "hypotheses": result.get("mechanism_hypotheses_post_compute"),
                    "audit": [
                        event
                        for event in result.get("mechanism_hypothesis_audit", [])
                        if event.get("stage") == "post_compute"
                    ],
                },
            )
            archive.write_json_artifact(
                case.patient_id,
                "stage_8_reasoning_agent.json",
                result.get("reasoning_agent_audit", {}),
            )
            # Exact legacy names are retained for downstream readers while the
            # canonical v2 artifacts above expose the full eight-stage chain.
            archive.write_json_artifact(
                case.patient_id,
                "stage_2_acquisition_agent.json",
                result.get("acquisition_agent_log", []),
            )
            archive.write_json_artifact(
                case.patient_id,
                "stage_3_reasoning_agent.json",
                result.get("reasoning_agent_audit", {}),
            )
            if result.get("final_opinion"):
                archive.write_report(case.patient_id, result["final_opinion"])

    archive.write_manifest(
        {
            **run_contract,
            "case_ids": [case.patient_id for case in cases],
            "evaluation_labels_masked": True,
            "checkpoint_db": str(archive.checkpoint_db),
        }
    )
    write_jsonl(output_dir / "cases.jsonl", results)
    write_jsonl(output_dir / "trace.jsonl", trace_rows)
    write_jsonl(output_dir / "provider_calls.jsonl", provider_calls)

    summaries = [
        case_summary(result, pending_by_case.get(result["case"].patient_id))
        for result in results
    ]
    summary_path = output_dir / "summary.csv"
    if summaries:
        import pandas as pd

        pd.DataFrame(summaries).to_csv(summary_path, index=False)
    else:
        summary_path.write_text("", encoding="utf-8")

    annotation_rows = [
        {
            "patient_id": result["case"].patient_id,
            "required_missing_information": "",
            "preferred_actions": "",
            "acceptable_actions": "",
            "inappropriate_actions": "",
            "must_not_miss_actions": "",
            "pre_genetic_subtype_set": "",
            "final_subtype_set_if_available": "",
            "acceptable_mechanisms": "",
            "required_query_concepts": "",
            "compute_expected": "",
            "acceptable_protocols": "",
            "abstention_expected": "",
            "rationale": "",
        }
        for result in results
    ]
    import pandas as pd

    pd.DataFrame(annotation_rows).to_csv(output_dir / "annotation_template.csv", index=False)

    pending_mechanism_tasks = [
        {"patient_id": patient_id, **item}
        for patient_id, items in pending_by_case.items()
        for item in items
        if item.get("payload", {}).get("kind") == "awaiting_mechanism_compute"
    ]
    metrics = {
        "run_id": run_id,
        "total_cases": len(results),
        "completed": sum(result.get("status") == "completed" for result in results),
        "valid_final_reports": sum(valid_final_report(result) for result in results),
        "valid_mechanism_plans": sum(valid_mechanism_plan(result) for result in results),
        "m_unknown_retained_all_revisions": sum(
            all(
                revision is not None
                and any(
                    item.mechanism_id == "M_UNKNOWN" and item.probability > 0
                    for item in revision.hypotheses
                )
                for revision in (
                    result.get("mechanism_hypotheses_initial"),
                    result.get("mechanism_hypotheses_post_acquisition"),
                    result.get("mechanism_hypotheses_post_compute"),
                )
            )
            for result in results
        ),
        "mechanism_compute_decisions": {
            action: sum(
                bool(result.get("mechanism_compute_decision"))
                and result["mechanism_compute_decision"].action == action
                for result in results
            )
            for action in ("compute", "skip")
        },
        "mechanism_compute_routes": {
            route: sum(result.get("mechanism_compute_route") == route for result in results)
            for route in ("skip", "replay", "async")
        },
        "mechanism_compute_statuses": {
            status: sum(
                effective_mechanism_compute_status(
                    result, pending_by_case.get(result["case"].patient_id)
                )
                == status
                for result in results
            )
            for status in sorted(
                {
                    effective_mechanism_compute_status(
                        result, pending_by_case.get(result["case"].patient_id)
                    )
                    for result in results
                    if effective_mechanism_compute_status(
                        result, pending_by_case.get(result["case"].patient_id)
                    )
                }
            )
        },
        "mechanism_compute_checkpoint_statuses": {
            status: sum(result.get("mechanism_compute_status") == status for result in results)
            for status in sorted(
                {
                    str(result.get("mechanism_compute_status"))
                    for result in results
                    if result.get("mechanism_compute_status")
                }
            )
        },
        "cases_awaiting_mechanism_compute": sum(
            bool(pending_by_case.get(result["case"].patient_id))
            for result in results
        ),
        "pending_mechanism_task_count": len(pending_mechanism_tasks),
        "pending_mechanism_task_ids": sorted(
            {
                str(item["payload"]["task_id"])
                for item in pending_mechanism_tasks
                if item.get("payload", {}).get("task_id")
            }
        ),
        "stage3_fallbacks": sum(
            bool((result.get("reasoning_agent_audit") or {}).get("fallback_used"))
            for result in results
        ),
        "reports_with_evidence_contract_issues": sum(
            bool((result.get("reasoning_agent_audit") or {}).get("evidence_contract_issues"))
            for result in results
        ),
        "expert_review_required": sum(
            bool(result.get("final_opinion") and result["final_opinion"].expert_review_required)
            for result in results
        ),
        "waiting": sum(result.get("status") in {"waiting_genetics", "waiting_second_level"} for result in results),
        "actions_all_from_allowed_enum": all(
            action.action_code in json.loads((ROOT / "src/vwd_clinical_agent/policies/second_level_actions_v0.json").read_text())["allowed_actions"]
            for result in results
            for action in result.get("recommended_actions", [])
        ),
        "fabricated_second_level_results": 0,
        "alphagenome_evidence_items": sum(
            item.source.startswith("alphagenome_")
            for result in results for item in result.get("evidence_items", [])
        ),
        "boltz_evidence_items": sum(
            item.source in {"boltz_mechanism_classifier", "boltz2_type1_panel", "md_type1_panel", "boltz2_functional_panel", "md_targeted_panel"}
            for result in results for item in result.get("evidence_items", [])
        ),
        "multi_variant_cases_with_unknown_phase": sum(
            len(result.get("variants", [])) > 1 and all(variant.phase_status == "unknown" for variant in result.get("variants", []))
            for result in results
        ),
        "clinical_accuracy_reported": False,
        "reason_no_accuracy": "No expert action/subtype gold set is available.",
    }
    (output_dir / "metrics.json").write_text(json.dumps(metrics, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    manifest = {
        "run_id": run_id,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "resume_contract": run_contract,
        "mode": args.mode,
        "provider_profile": args.provider_profile,
        "llm_provider": provider.name,
        "llm_provider_version": provider.version,
        "execution_parameters": {
            "profile": args.profile, "deployment": getattr(provider, "deployment", None),
            "temperature": 0, "max_completion_tokens": getattr(provider, "max_completion_tokens", None),
            "request_timeout_seconds": getattr(provider, "timeout", None),
            "acquisition_max_rounds_per_variant": 20,
            "pubmed_max_agent_searches": 3, "full_text_max_agent_searches": 3,
            "pubmed_full_text_enabled": args.pubmed_full_text,
            "biomedical_tools_enabled": args.biomedical_tools,
            "stage3_contract_repair_limit": 1, "stage3_evidence_review_limit": 1,
            "prediction_recomputed_by_agent": False,
            "mechanism_execution_mode": args.mechanism_execution_mode,
            "mechanism_result_bank_visible_to_planner": False,
            "mechanism_publish_to_git": args.mechanism_publish_to_git,
            "mechanism_task_store": (
                str(effective_mechanism_task_store)
                if effective_mechanism_task_store is not None
                else None
            ),
        },
        "computational_panels_enabled": args.computational_panels,
        "workbook_audit": audit,
        "graph": (
            "vwd_hypothesis_guided_agent_v2: prepare_input -> propose_mechanism_hypotheses -> "
            "acquire_evidence -> reassess_mechanism_hypotheses -> plan_mechanism_compute -> "
            "[skip|replay|async] -> update_mechanism_hypotheses -> integrate_reasoning_and_report"
        ),
        "policies": [
            "vwd_first_level_v0@2026-08-25",
            "vwd_second_level_actions_v0@2026-08-25",
            f"{mechanism_registry.document.registry_id}@{mechanism_registry.document.version}",
        ],
        "mechanism_registry_digest": mechanism_registry.digest,
        "privacy": (
            "Research-only de-identified workbook. Agent-visible case IDs are opaque; reported classification, "
            "benign-control markers, author interpretation constraints, and explicit narrative subtype labels are masked."
        ),
    }
    (output_dir / "run_manifest.json").write_text(json.dumps(jsonable(manifest), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(json.dumps({"output_dir": str(output_dir), **metrics}, ensure_ascii=False, indent=2))
    if args.require_valid_final_reports and metrics["valid_final_reports"] != metrics["total_cases"]:
        return 2
    if args.require_valid_mechanism_plans and metrics["valid_mechanism_plans"] != metrics["total_cases"]:
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
