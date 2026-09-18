from __future__ import annotations

from copy import deepcopy
from hashlib import sha256
from difflib import SequenceMatcher
import json
import re
from typing import Any, Literal
from uuid import uuid4

from langgraph.graph import END, START, StateGraph
from pydantic import ValidationError

from .acquisition import AgenticEvidenceAcquirer, summarize_fhir_bundle
from .azure import DeterministicLLMProvider, LLMProvider
from .mechanism_planning import (
    JSONMechanismResultBank,
    decision_to_task_proposal,
    deterministic_compute_decision,
    deterministic_hypothesis_set,
    eligible_protocols,
    registry_hypothesis_catalog,
    replay_bundle,
    validate_compute_decision,
    validate_hypothesis_set,
)
from .mechanistic_tasks import (
    DEFAULT_REGISTRY_PATH,
    MechanismTaskRequest,
    MechanismTaskResult,
    ProtocolRegistry,
    content_digest,
    validate_task_request,
    validate_task_result,
)
from .prompts import (
    HYPOTHESIS_REVISION_SYSTEM_PROMPT,
    HYPOTHESIS_SYSTEM_PROMPT,
    MECHANISM_PLANNING_SYSTEM_PROMPT,
    REASONING_GAP_SYSTEM_PROMPT,
    REASONING_REPAIR_SYSTEM_PROMPT,
    REASONING_SYSTEM_PROMPT,
)
from .schemas import (
    ClinicalAction,
    EvidenceGapDecision,
    EvidenceItem,
    FinalClinicalPackage,
    MechanismComputeDecision,
    MechanismHypothesisSet,
    MechanismReplayRecord,
    MechanismReasoningOutput,
    PatientCase,
    SafetyFlag,
    SubtypeTendency,
    TraceEvent,
    VWDWorkflowState,
    utc_now,
)
from .tools.computational_fhir import ComputationalPanelFHIRProvider
from .tools.computational_panel import LocalComputationalPanelProvider
from .tools.base import ToolRequest
from .tools.fhir import FHIRBundle
from .tools.guideline_reference import interpretation_reference_bundle
from .tools.matrix import EvidenceToolMatrix
from .tools.patient_context import PatientContextFHIRProvider
from .workbook import mask_evaluation_text


def _trace(state: VWDWorkflowState, node: str, **detail: Any) -> TraceEvent:
    return TraceEvent(
        run_id=state.get("run_id") or "",
        case_id=state["case"].patient_id,
        node=node,
        timestamp=utc_now(),
        detail=detail,
    )


def _opaque_id(value: str) -> str:
    if value.startswith("EVAL-"):
        return value
    return "EVAL-" + sha256(value.encode("utf-8")).hexdigest()[:12].upper()


def sanitize_case_for_agent(case: PatientCase) -> PatientCase:
    """Enforce label masking even for cases not loaded by LocalWorkbookProvider."""

    source_patient_id = case.source_lookup_id or case.patient_id
    public_patient_id = _opaque_id(case.patient_id)
    variants = []
    for variant in case.variants:
        source_variant_id = variant.source_lookup_id or variant.source_row_id
        variants.append(
            variant.model_copy(
                update={
                    "source_row_id": f"{public_patient_id}_VARIANT_{variant.variant_index}",
                    "source_lookup_id": source_variant_id,
                    "reported_acmg": None,
                    "benign_reported": False,
                }
            )
        )
    context = case.clinical_context.model_copy(
        update={
            "disease_course": mask_evaluation_text(case.clinical_context.disease_course),
            "symptoms": mask_evaluation_text(case.clinical_context.symptoms),
            "family_history": mask_evaluation_text(case.clinical_context.family_history),
            "prior_treatment": mask_evaluation_text(case.clinical_context.prior_treatment),
            "comorbidity": mask_evaluation_text(case.clinical_context.comorbidity),
            "parental_phenotype": mask_evaluation_text(case.clinical_context.parental_phenotype),
            "interpretation_constraints": [],
        }
    )
    return case.model_copy(
        update={
            "patient_id": public_patient_id,
            "source_lookup_id": source_patient_id,
            "episode_id": f"{public_patient_id}_EPISODE_1",
            "source_row_ids": [variant.source_row_id for variant in variants],
            "variants": variants,
            "clinical_context": context,
        }
    )


def prepare_input_stage(
    state: VWDWorkflowState,
    computational_provider: LocalComputationalPanelProvider | None,
) -> dict[str, Any]:
    """Stage 1: mask labels, derive neutral metrics, and prepare FHIR inputs."""

    case = sanitize_case_for_agent(state["case"])
    labs = case.first_level
    missing: list[str] = []
    for name, value in (("VWF:Ag", labs.vwf_ag), ("VWF:Act", labs.vwf_act), ("FVIII:C", labs.fviii_c)):
        if not value.observed:
            missing.append(name)
    ratio: float | None = None
    if labs.vwf_ag.observed and labs.vwf_act.observed and labs.vwf_ag.value not in (None, 0):
        ratio = labs.vwf_act.value / labs.vwf_ag.value
    elif labs.vwf_ag.value == 0 and labs.vwf_act.observed:
        missing.append("VWF:Act/VWF:Ag:denominator_zero")
    else:
        missing.append("VWF:Act/VWF:Ag:not_computable")

    bundle = PatientContextFHIRProvider().collect(case)
    _merge_bundle(bundle, interpretation_reference_bundle(case.patient_id))
    evidence_items: list[EvidenceItem] = []
    computational_statuses: list[dict[str, Any]] = []
    provider_calls: list[dict[str, Any]] = []
    if computational_provider is not None:
        fhir_provider = ComputationalPanelFHIRProvider()
        for variant in case.variants:
            items, statuses = computational_provider.collect(
                patient_id=case.patient_id,
                lookup_patient_id=case.source_lookup_id,
                variant=variant,
            )
            evidence_items.extend(items)
            computational_statuses.append(statuses)
            _merge_bundle(
                bundle,
                fhir_provider.collect(
                    patient_id=case.patient_id,
                    variant=variant,
                    items=items,
                    statuses=statuses,
                ),
            )
        provider_calls.append(
            {
                "provider": computational_provider.name,
                "version": computational_provider.version,
                "stage": "input_preparation",
                "case_id": case.patient_id,
                "status": "ok",
                "items_returned": len(evidence_items),
                "variant_statuses": computational_statuses,
            }
        )

    provided_second_level = state.get("second_level_bundle")
    second_level_status = "not_observed"
    if isinstance(provided_second_level, FHIRBundle):
        _merge_bundle(bundle, provided_second_level)
        if any(report.get("status") == "final" for report in provided_second_level.resources("DiagnosticReport")):
            second_level_status = "observed"

    return {
        "run_id": state.get("run_id") or str(uuid4()),
        "case": case,
        "first_level": labs,
        "variants": case.variants,
        "vwf_act_ag_ratio": ratio,
        "missing_critical_fields": missing,
        "pre_genetic_hypotheses": [],
        "candidate_subtypes": [],
        "evidence_items": evidence_items,
        "fhir_evidence_bundle": bundle,
        "provider_calls": provider_calls,
        "second_level_status": second_level_status,
        "status": "running",
        "input_preparation_audit": {
            "stage": "input_preparation",
            "case": case.model_dump(mode="json"),
            "derived_metrics": {"vwf_activity_antigen_ratio": ratio},
            "masked_fields": [
                "source case/row identifiers",
                "reported ACMG/HGMD classification",
                "benign-control marker",
                "author interpretation constraints",
                "explicit narrative subtype labels",
            ],
            "subtype_rules_applied": 0,
            "fhir_bundle": bundle.model_dump(mode="json"),
        },
        "acquisition_agent_log": [],
        "acquisition_complete": False,
        "mechanism_hypothesis_audit": [],
        "mechanism_compute_audit": [],
        "mechanism_compute_status": "not_requested",
        "reasoning_agent_audit": {},
        "safety_flags": [],
        "trace": [
            _trace(
                {**state, "case": case},
                "prepare_input",
                labels_masked=True,
                subtype_rules_applied=0,
                activity_antigen_ratio=ratio,
                fhir_resources=len(bundle.entry),
                computational_resources=len(evidence_items),
            )
        ],
    }


def _bundle_reference_ids(
    bundle: FHIRBundle | None,
    *,
    clinical_only: bool = False,
) -> set[str]:
    if not isinstance(bundle, FHIRBundle):
        return set()
    references: set[str] = set()
    for resource in bundle.resources():
        resource_type = str(resource.get("resourceType", ""))
        resource_id = str(resource.get("id", ""))
        if not resource_type or not resource_id or resource_type == "Provenance":
            continue
        if clinical_only:
            name = str((resource.get("code") or {}).get("text", "")).casefold()
            if resource_type not in {"Patient", "Observation"}:
                continue
            if "computational" in name or name.startswith("pubmed"):
                continue
        references.add(f"{resource_type}/{resource_id}")
    return references


def _controller_hypothesis_payload(
    raw: dict[str, Any],
    *,
    revision: Literal["initial", "post_acquisition", "post_compute"],
    registry: ProtocolRegistry,
    evidence_snapshot_digest: str,
    parent_revision_digest: str | None,
) -> dict[str, Any]:
    """Fill controller-owned provenance and ontology fields before validation."""

    payload = deepcopy(raw)
    payload["schema_version"] = "vwd-mechanism-hypotheses-v1"
    payload["revision"] = revision
    payload["registry_digest"] = registry.digest
    payload["evidence_snapshot_digest"] = evidence_snapshot_digest
    payload["parent_revision_digest"] = parent_revision_digest
    for hypothesis in payload.get("hypotheses", []):
        if not isinstance(hypothesis, dict):
            continue
        mechanism_id = str(hypothesis.get("mechanism_id", ""))
        definition = registry.mechanisms.get(mechanism_id)
        if definition is not None:
            # Static ontology is controller-owned; the model cannot hallucinate
            # or silently alter a mechanism-to-subtype mapping.
            hypothesis["subtype_targets"] = list(definition.subtype_targets)
    return payload


def _validate_post_compute_direction(
    previous: MechanismHypothesisSet,
    revised: MechanismHypothesisSet,
    assessment: dict[str, Any],
    *,
    new_evidence_refs: set[str] | None = None,
) -> None:
    before = {item.mechanism_id: item for item in previous.hypotheses}
    after = {item.mechanism_id: item for item in revised.hypotheses}
    supported = set(assessment.get("supports") or [])
    contradicted = set(assessment.get("contradicts") or [])
    for mechanism_id in supported:
        if mechanism_id not in after:
            raise ValueError(f"Supported mechanism disappeared after compute: {mechanism_id}")
        if after[mechanism_id].probability + 1e-9 < before.get(
            mechanism_id, after[mechanism_id]
        ).probability:
            raise ValueError(f"Supported mechanism probability decreased after compute: {mechanism_id}")
    for mechanism_id in contradicted:
        if mechanism_id not in after:
            continue
        if after[mechanism_id].probability - 1e-9 > before.get(
            mechanism_id, after[mechanism_id]
        ).probability:
            raise ValueError(f"Contradicted mechanism probability increased after compute: {mechanism_id}")

    result_refs = set(new_evidence_refs or ())
    if not result_refs:
        return
    for mechanism_id, hypothesis in after.items():
        prior = before.get(mechanism_id)
        prior_evidence = set(prior.evidence_refs) if prior is not None else set()
        prior_counterevidence = set(prior.counterevidence_refs) if prior is not None else set()
        added_evidence = (set(hypothesis.evidence_refs) - prior_evidence) & result_refs
        added_counterevidence = (
            set(hypothesis.counterevidence_refs) - prior_counterevidence
        ) & result_refs
        if mechanism_id in supported:
            if not added_evidence or added_counterevidence:
                raise ValueError(
                    "Supported mechanism must cite new result evidence only as supporting "
                    f"evidence: {mechanism_id}"
                )
        elif mechanism_id in contradicted:
            if not added_counterevidence or added_evidence:
                raise ValueError(
                    "Contradicted mechanism must cite new result evidence only as "
                    f"counterevidence: {mechanism_id}"
                )
        elif added_evidence or added_counterevidence:
            raise ValueError(
                "Mechanism outside the directional assessment cited new result evidence: "
                f"{mechanism_id}"
            )


def _validate_hypothesis_revision_continuity(
    previous: MechanismHypothesisSet,
    revised: MechanismHypothesisSet,
) -> None:
    """Prevent IDs from being silently reassigned across hypothesis revisions."""

    previous_by_mechanism = {
        item.mechanism_id: item.hypothesis_id for item in previous.hypotheses
    }
    revised_by_mechanism = {
        item.mechanism_id: item.hypothesis_id for item in revised.hypotheses
    }
    for mechanism_id in previous_by_mechanism.keys() & revised_by_mechanism.keys():
        if previous_by_mechanism[mechanism_id] != revised_by_mechanism[mechanism_id]:
            raise ValueError(
                f"Hypothesis ID changed for retained mechanism {mechanism_id}: "
                f"{previous_by_mechanism[mechanism_id]} -> {revised_by_mechanism[mechanism_id]}"
            )
    previous_by_id = {
        item.hypothesis_id: item.mechanism_id for item in previous.hypotheses
    }
    revised_by_id = {item.hypothesis_id: item.mechanism_id for item in revised.hypotheses}
    for hypothesis_id in previous_by_id.keys() & revised_by_id.keys():
        if previous_by_id[hypothesis_id] != revised_by_id[hypothesis_id]:
            raise ValueError(
                f"Hypothesis ID {hypothesis_id} was reassigned from "
                f"{previous_by_id[hypothesis_id]} to {revised_by_id[hypothesis_id]}"
            )


def _run_hypothesis_revision(
    *,
    state: VWDWorkflowState,
    llm_provider: LLMProvider,
    registry: ProtocolRegistry,
    revision: Literal["initial", "post_acquisition", "post_compute"],
    evidence_payload: list[dict[str, Any]],
    allowed_evidence_refs: set[str],
    previous: MechanismHypothesisSet | None = None,
    mechanism_assessment: dict[str, Any] | None = None,
    result_status: str | None = None,
    new_evidence_refs: set[str] | None = None,
) -> tuple[MechanismHypothesisSet, dict[str, Any], dict[str, Any], SafetyFlag | None]:
    evidence_snapshot_digest = content_digest(evidence_payload)
    parent_digest = content_digest(previous) if previous is not None else None
    prompt_payload = {
        "stage": (
            "mechanism_hypothesis_generation"
            if revision == "initial"
            else "mechanism_hypothesis_revision"
        ),
        "requested_revision": revision,
        "case": state["case"].model_dump(mode="json"),
        "derived_metrics": {"vwf_activity_antigen_ratio": state.get("vwf_act_ag_ratio")},
        "mechanism_catalog": registry_hypothesis_catalog(registry),
        "registry_digest": registry.digest,
        "allowed_evidence_references": sorted(allowed_evidence_refs),
        "evidence_snapshot": evidence_payload,
        "required_schema": MechanismHypothesisSet.model_json_schema(),
    }
    if previous is not None:
        prompt_payload["prior_hypotheses"] = previous.model_dump(mode="json")
    if result_status is not None:
        prompt_payload["mechanism_result_status"] = result_status
    if mechanism_assessment is not None:
        prompt_payload["mechanism_assessment"] = mechanism_assessment
    system_prompt = (
        HYPOTHESIS_SYSTEM_PROMPT
        if revision == "initial"
        else HYPOTHESIS_REVISION_SYSTEM_PROMPT
    )
    raw_result: dict[str, Any] = {}
    validation_error: str | None = None
    fallback_used = False
    try:
        if isinstance(llm_provider, DeterministicLLMProvider):
            result = deterministic_hypothesis_set(
                case=state["case"],
                ratio=state.get("vwf_act_ag_ratio"),
                registry=registry,
                revision=revision,
                previous=previous,
                mechanism_assessment=mechanism_assessment,
                new_evidence_refs=new_evidence_refs or (),
            )
            raw_result = result.model_dump(mode="json")
        else:
            raw_result = llm_provider.complete_json(
                system_prompt,
                json.dumps(prompt_payload, ensure_ascii=False),
            )
            controlled = _controller_hypothesis_payload(
                raw_result,
                revision=revision,
                registry=registry,
                evidence_snapshot_digest=evidence_snapshot_digest,
                parent_revision_digest=parent_digest,
            )
            result = validate_hypothesis_set(
                controlled,
                case=state["case"],
                registry=registry,
                revision=revision,
                allowed_evidence_refs=allowed_evidence_refs,
            )
            if previous is not None:
                _validate_hypothesis_revision_continuity(previous, result)
            if revision == "post_compute" and previous is not None and mechanism_assessment:
                _validate_post_compute_direction(
                    previous,
                    result,
                    mechanism_assessment,
                    new_evidence_refs=set(new_evidence_refs or ()),
                )
    except Exception as exc:
        fallback_used = True
        validation_error = f"{type(exc).__name__}: {exc}"
        result = deterministic_hypothesis_set(
            case=state["case"],
            ratio=state.get("vwf_act_ag_ratio"),
            registry=registry,
            revision=revision,
            previous=previous,
            mechanism_assessment=mechanism_assessment if result_status == "completed" else None,
            new_evidence_refs=new_evidence_refs or (),
        )

    result = result.model_copy(
        update={
            "registry_digest": registry.digest,
            "evidence_snapshot_digest": evidence_snapshot_digest,
            "parent_revision_digest": parent_digest,
        }
    )
    result = validate_hypothesis_set(
        result,
        case=state["case"],
        registry=registry,
        revision=revision,
        allowed_evidence_refs=allowed_evidence_refs,
    )
    if previous is not None:
        _validate_hypothesis_revision_continuity(previous, result)
    if revision == "post_compute" and previous is not None and mechanism_assessment:
        _validate_post_compute_direction(
            previous,
            result,
            mechanism_assessment,
            new_evidence_refs=set(new_evidence_refs or ()),
        )
    audit = {
        "stage": revision,
        "system_prompt": system_prompt,
        "user_prompt": prompt_payload,
        "raw_provider_response": raw_result,
        "validated_hypotheses": result.model_dump(mode="json"),
        "validation_error": validation_error,
        "fallback_used": fallback_used,
        "registry_digest": registry.digest,
        "evidence_snapshot_digest": evidence_snapshot_digest,
        "parent_revision_digest": parent_digest,
        "transport_events": list(getattr(llm_provider, "last_transport_events", [])),
    }
    provider_call = {
        "provider": llm_provider.name,
        "version": llm_provider.version,
        "deployment": getattr(llm_provider, "deployment", None),
        "stage": f"mechanism_hypotheses_{revision}",
        "case_id": state["case"].patient_id,
        "status": "fallback" if fallback_used else "ok",
        "strict_schema_valid": not fallback_used,
        "diagnostics": [validation_error] if validation_error else [],
        "automatic_retry": False,
    }
    flag = None
    if fallback_used:
        flag = SafetyFlag(
            code=f"mechanism_hypothesis_{revision}_fallback",
            severity="warning",
            message=(
                f"The {revision} mechanism-hypothesis response failed strict validation; "
                "the transparent deterministic baseline was retained."
            ),
        )
    return result, audit, provider_call, flag


def propose_mechanism_hypotheses_stage(
    state: VWDWorkflowState,
    llm_provider: LLMProvider,
    registry: ProtocolRegistry,
) -> dict[str, Any]:
    """First Agent node: propose competing mechanisms before retrieval."""

    allowed = _bundle_reference_ids(state.get("fhir_evidence_bundle"), clinical_only=True)
    hypotheses, audit, provider_call, flag = _run_hypothesis_revision(
        state=state,
        llm_provider=llm_provider,
        registry=registry,
        revision="initial",
        evidence_payload=[],
        allowed_evidence_refs=allowed,
    )
    flags = list(state.get("safety_flags", []))
    if flag is not None:
        flags.append(flag)
    return {
        "mechanism_hypotheses_initial": hypotheses,
        "mechanism_hypotheses": hypotheses,
        "mechanism_hypothesis_audit": [audit],
        "provider_calls": [provider_call],
        "safety_flags": flags,
        "trace": [
            _trace(
                state,
                "propose_mechanism_hypotheses",
                hypothesis_ids=[item.hypothesis_id for item in hypotheses.hypotheses],
                mechanism_ids=[item.mechanism_id for item in hypotheses.hypotheses],
                fallback=audit["fallback_used"],
                open_set_retained=True,
            )
        ],
    }


def reassess_mechanism_hypotheses_stage(
    state: VWDWorkflowState,
    llm_provider: LLMProvider,
    registry: ProtocolRegistry,
) -> dict[str, Any]:
    """Revise search priors after low-cost evidence acquisition."""

    previous = state["mechanism_hypotheses"]
    evidence = _reasoning_evidence(state)
    allowed = {str(item["resource_id"]) for item in evidence}
    hypotheses, audit, provider_call, flag = _run_hypothesis_revision(
        state=state,
        llm_provider=llm_provider,
        registry=registry,
        revision="post_acquisition",
        evidence_payload=evidence,
        allowed_evidence_refs=allowed,
        previous=previous,
    )
    flags = list(state.get("safety_flags", []))
    if flag is not None:
        flags.append(flag)
    return {
        "mechanism_hypotheses_post_acquisition": hypotheses,
        "mechanism_hypotheses": hypotheses,
        "mechanism_hypothesis_audit": [audit],
        "provider_calls": [provider_call],
        "safety_flags": flags,
        "trace": [
            _trace(
                state,
                "reassess_mechanism_hypotheses",
                hypothesis_ids=[item.hypothesis_id for item in hypotheses.hypotheses],
                mechanism_ids=[item.mechanism_id for item in hypotheses.hypotheses],
                fallback=audit["fallback_used"],
                acquired_evidence_count=len(evidence),
            )
        ],
    }


def acquisition_stage(
    state: VWDWorkflowState,
    llm_provider: LLMProvider,
    matrix: EvidenceToolMatrix | None,
) -> dict[str, Any]:
    """Stage 2: let an agent choose queries/tools and inspect FHIR results."""

    if matrix is None:
        return {
            "acquisition_complete": True,
            "trace": [_trace(state, "acquire_evidence", tools_available=False, calls=0)],
        }
    bundle = state.get("fhir_evidence_bundle")
    if not isinstance(bundle, FHIRBundle):
        bundle = FHIRBundle(type="collection")
    acquirer = AgenticEvidenceAcquirer(
        llm_provider=llm_provider,
        matrix=matrix,
        required_tools={
            "ensembl_variant_recoder", "gnomad_graphql", "open_cravat",
            "clingen_erepo", "vwf_domain_annotator", "pubmed_eutils",
        },
    )
    merged, audit, calls, seen_refs, acquisition_complete = acquirer.acquire(
        case=state["case"],
        bundle=bundle,
        hypotheses=state.get("mechanism_hypotheses"),
    )
    flags = list(state.get("safety_flags", []))
    for call in calls:
        if call.get("stage") == "acquisition_tool" and call.get("status") == "error":
            flags.append(
                SafetyFlag(
                    code=f"tool_{call.get('provider')}_error",
                    severity="warning",
                    message=f"{call.get('provider')} failed during acquisition; failure is missing evidence, not benign evidence.",
                )
            )
    if not acquisition_complete:
        flags.append(
            SafetyFlag(
                code="acquisition_incomplete",
                severity="warning",
                message=(
                    "The acquisition agent reached its round limit or produced an invalid decision before "
                    "an accepted finish action; downstream reasoning must treat this as incomplete evidence."
                ),
            )
        )
    return {
        "fhir_evidence_bundle": merged,
        "provider_calls": calls,
        "acquisition_agent_log": audit,
        "agent_visible_evidence_refs": sorted(seen_refs),
        "acquisition_complete": acquisition_complete,
        "safety_flags": flags,
        "trace": [
            _trace(
                state,
                "acquire_evidence",
                planner="deterministic_fallback" if isinstance(llm_provider, DeterministicLLMProvider) else "llm",
                decisions=sum(call.get("stage") == "acquisition_planner" for call in calls),
                tool_calls=sum(call.get("stage") == "acquisition_tool" for call in calls),
                fhir_resources=len(merged.entry),
                acquisition_complete=acquisition_complete,
            )
        ],
    }


def _mechanism_protocol_options(
    *,
    case: PatientCase,
    hypotheses: MechanismHypothesisSet,
    registry: ProtocolRegistry,
) -> list[dict[str, Any]]:
    """Build the controller-validated protocol menu shown to the VOI agent."""

    variants = {item.source_row_id: item for item in case.variants}
    rows: list[dict[str, Any]] = []
    for hypothesis in hypotheses.hypotheses:
        per_variant: list[dict[str, Any]] = []
        for variant_id in hypothesis.variant_ids:
            variant = variants.get(variant_id)
            if variant is None:
                continue
            protocol_ids = eligible_protocols(
                registry=registry,
                hypothesis=hypothesis,
                variant=variant,
            )
            per_variant.append(
                {
                    "variant_id": variant_id,
                    "hgvs_c": variant.hgvs_c,
                    "hgvs_p": variant.hgvs_p,
                    "eligible_protocols": [
                        {
                            "protocol_id": protocol_id,
                            "version": registry.protocols[protocol_id].version,
                            "title": registry.protocols[protocol_id].title,
                            "required_measurements": registry.protocols[
                                protocol_id
                            ].required_measurement_ids,
                            "interpretation_boundary": registry.protocols[
                                protocol_id
                            ].interpretation_boundary,
                        }
                        for protocol_id in protocol_ids
                    ],
                }
            )
        rows.append(
            {
                "hypothesis_id": hypothesis.hypothesis_id,
                "mechanism_id": hypothesis.mechanism_id,
                "probability": hypothesis.probability,
                "evidence_gaps": hypothesis.evidence_gaps,
                "variants": per_variant,
            }
        )
    return rows


def plan_mechanism_compute_stage(
    state: VWDWorkflowState,
    llm_provider: LLMProvider,
    registry: ProtocolRegistry,
    *,
    execution_mode: Literal["skip", "replay", "async"],
    result_provider: JSONMechanismResultBank | Any | None,
    async_workflow: Any | None,
) -> dict[str, Any]:
    """Make a scientific VOI decision, then select an execution route separately."""

    hypotheses = state["mechanism_hypotheses"]
    evidence = _reasoning_evidence(state)
    protocol_options = _mechanism_protocol_options(
        case=state["case"], hypotheses=hypotheses, registry=registry
    )
    prompt_payload = {
        "stage": "mechanism_compute_value_of_information",
        "case_id": state["case"].patient_id,
        "mechanism_hypotheses": hypotheses.model_dump(mode="json"),
        "evidence_snapshot": evidence,
        "evidence_snapshot_digest": content_digest(evidence),
        "acquisition_complete": state.get("acquisition_complete", False),
        "controller_validated_protocol_options": protocol_options,
        "planning_policy": registry.document.planning_policy.model_dump(mode="json"),
        "decision_boundary": (
            "Decide only whether a protocol-conformant computation has enough expected information "
            "gain to discriminate retained mechanisms. Backend availability, replay-bank contents, "
            "and retrospective labels are deliberately unavailable to this decision."
        ),
        "required_schema": MechanismComputeDecision.model_json_schema(),
    }
    raw_result: dict[str, Any] = {}
    validation_error: str | None = None
    fallback_used = False
    try:
        if isinstance(llm_provider, DeterministicLLMProvider):
            decision = deterministic_compute_decision(
                case=state["case"],
                hypotheses=hypotheses,
                registry=registry,
                acquisition_complete=state.get("acquisition_complete", False),
            )
            raw_result = decision.model_dump(mode="json")
        else:
            raw_result = llm_provider.complete_json(
                MECHANISM_PLANNING_SYSTEM_PROMPT,
                json.dumps(prompt_payload, ensure_ascii=False),
            )
            decision = validate_compute_decision(
                raw_result,
                case=state["case"],
                hypotheses=hypotheses,
                registry=registry,
                acquisition_complete=state.get("acquisition_complete", False),
            )
    except Exception as exc:
        fallback_used = True
        validation_error = f"{type(exc).__name__}: {exc}"
        decision = deterministic_compute_decision(
            case=state["case"],
            hypotheses=hypotheses,
            registry=registry,
            acquisition_complete=state.get("acquisition_complete", False),
        )

    # Apply the same controller checks to deterministic and fallback decisions.
    decision = validate_compute_decision(
        decision,
        case=state["case"],
        hypotheses=hypotheses,
        registry=registry,
        acquisition_complete=state.get("acquisition_complete", False),
    )
    proposal_payload: dict[str, Any] | None = None
    proposal_error: str | None = None
    if decision.action == "compute":
        try:
            proposal = decision_to_task_proposal(
                case=state["case"],
                hypotheses=hypotheses,
                decision=decision,
                registry=registry,
                current_evidence_refs=[str(item["resource_id"]) for item in evidence],
            )
            proposal_payload = proposal.model_dump(mode="json")
        except Exception as exc:
            proposal_error = f"{type(exc).__name__}: {exc}"

    route: Literal["skip", "replay", "async"] = "skip"
    if decision.action == "compute" and proposal_payload is not None:
        if execution_mode == "replay" and result_provider is not None:
            route = "replay"
        elif execution_mode == "async" and async_workflow is not None:
            route = "async"
    compute_status = (
        "not_requested"
        if decision.action == "skip"
        else "proposed"
        if route in {"replay", "async"}
        else "deferred"
    )

    audit = {
        "stage": "mechanism_compute_planning",
        "system_prompt": MECHANISM_PLANNING_SYSTEM_PROMPT,
        "user_prompt": prompt_payload,
        "raw_provider_response": raw_result,
        "validated_decision": decision.model_dump(mode="json"),
        "validation_error": validation_error,
        "fallback_used": fallback_used,
        "proposal": proposal_payload,
        "proposal_error": proposal_error,
        # Controller routing is archived next to, but never included in, the
        # scientific planner prompt.  This makes policy decisions evaluable
        # independently from replay coverage or live-compute availability.
        "controller_route": {
            "requested_execution_mode": execution_mode,
            "result_provider_available": result_provider is not None,
            "async_workflow_available": async_workflow is not None,
            "selected_route": route,
        },
        "transport_events": list(getattr(llm_provider, "last_transport_events", [])),
    }
    provider_call = {
        "provider": llm_provider.name,
        "version": llm_provider.version,
        "deployment": getattr(llm_provider, "deployment", None),
        "stage": "mechanism_compute_planning",
        "case_id": state["case"].patient_id,
        "status": "fallback" if fallback_used else "ok",
        "decision": decision.action,
        "strict_schema_valid": not fallback_used,
        "diagnostics": [item for item in (validation_error, proposal_error) if item],
        "automatic_retry": False,
    }
    flags = list(state.get("safety_flags", []))
    if fallback_used:
        flags.append(
            SafetyFlag(
                code="mechanism_compute_plan_fallback",
                severity="warning",
                message=(
                    "The mechanism-compute planning response failed strict validation; the "
                    "transparent deterministic VOI policy was used."
                ),
            )
        )
    if proposal_error:
        flags.append(
            SafetyFlag(
                code="mechanism_task_proposal_invalid",
                severity="critical",
                message=(
                    "The scientific compute decision could not be converted into a locked task "
                    f"proposal: {proposal_error}"
                ),
            )
        )
    update: dict[str, Any] = {
        "mechanism_compute_decision": decision,
        "mechanism_compute_route": route,
        "mechanism_compute_status": compute_status,
        "mechanism_compute_audit": [audit],
        "provider_calls": [provider_call],
        "safety_flags": flags,
        "trace": [
            _trace(
                state,
                "plan_mechanism_compute",
                scientific_action=decision.action,
                expected_information_gain=decision.expected_information_gain,
                execution_route=route,
                fallback=fallback_used,
            )
        ],
    }
    if proposal_payload is not None:
        update["mechanism_task_proposal"] = proposal_payload
        update["proposal"] = proposal_payload
    return update


def skip_mechanism_compute_stage(state: VWDWorkflowState) -> dict[str, Any]:
    """Record either a scientific skip or an operationally deferred computation."""

    decision = state["mechanism_compute_decision"]
    deferred = decision.action == "compute"
    status = "deferred" if deferred else "not_requested"
    flags = list(state.get("safety_flags", []))
    if deferred:
        flags.append(
            SafetyFlag(
                code="mechanism_compute_deferred",
                severity="warning",
                message=(
                    "The scientific policy requested a discriminating mechanism computation, but "
                    "the configured execution route did not run it; uncertainty is preserved."
                ),
            )
        )
    return {
        "mechanism_compute_status": status,
        "mechanism_compute_audit": [
            {
                "stage": "mechanism_compute_execution",
                "route": "skip",
                "scientific_action": decision.action,
                "status": status,
                "reason": (
                    "scientific_policy_selected_skip"
                    if not deferred
                    else "compute_requested_but_execution_not_configured"
                ),
            }
        ],
        "safety_flags": flags,
        "trace": [
            _trace(
                state,
                "skip_mechanism_compute",
                scientific_action=decision.action,
                status=status,
            )
        ],
    }


def replay_mechanism_result_stage(
    state: VWDWorkflowState,
    result_provider: JSONMechanismResultBank | Any | None,
    registry: ProtocolRegistry,
) -> dict[str, Any]:
    """Retrieve only an exact, prevalidated mechanism-compute result."""

    flags = list(state.get("safety_flags", []))
    proposal = state.get("mechanism_task_proposal") or state.get("proposal")
    record: MechanismReplayRecord | None = None
    error: str | None = None
    if result_provider is None:
        error = "No mechanism result provider is configured"
    elif not proposal:
        error = "No validated mechanism task proposal is available"
    else:
        try:
            found = result_provider.lookup(proposal)
            record = MechanismReplayRecord.model_validate(found) if found is not None else None
        except Exception as exc:
            error = f"{type(exc).__name__}: {exc}"

    provider_name = getattr(result_provider, "name", "mechanism_result_provider")
    provider_version = getattr(result_provider, "version", "unknown")
    if error is not None:
        flags.append(
            SafetyFlag(
                code="mechanism_replay_error",
                severity="critical",
                message=f"Mechanism result replay failed closed: {error}",
            )
        )
        return {
            "mechanism_compute_status": "failed",
            "mechanism_compute_audit": [
                {
                    "stage": "mechanism_compute_execution",
                    "route": "replay",
                    "status": "failed",
                    "error": error,
                }
            ],
            "provider_calls": [
                {
                    "provider": provider_name,
                    "version": provider_version,
                    "stage": "mechanism_result_replay",
                    "case_id": state["case"].patient_id,
                    "status": "error",
                    "diagnostics": [error],
                }
            ],
            "safety_flags": flags,
            "trace": [_trace(state, "replay_mechanism_result", status="failed")],
        }
    if record is None:
        flags.append(
            SafetyFlag(
                code="mechanism_replay_miss",
                severity="warning",
                message=(
                    "No exact signed result-bank record matched the locked mechanism task; no "
                    "approximate or cross-case result was substituted."
                ),
            )
        )
        return {
            "mechanism_compute_status": "replay_miss",
            "mechanism_compute_audit": [
                {
                    "stage": "mechanism_compute_execution",
                    "route": "replay",
                    "status": "replay_miss",
                    "exact_signature_required": True,
                }
            ],
            "provider_calls": [
                {
                    "provider": provider_name,
                    "version": provider_version,
                    "stage": "mechanism_result_replay",
                    "case_id": state["case"].patient_id,
                    "status": "not_found",
                }
            ],
            "safety_flags": flags,
            "trace": [_trace(state, "replay_mechanism_result", status="replay_miss")],
        }

    result = MechanismTaskResult.model_validate(record.result)
    bundle = replay_bundle(
        record,
        registry=registry,
        artifact_root=getattr(result_provider, "artifact_root", None),
    )
    return {
        "mechanism_compute_status": "replayed",
        "result_status": result.status,
        "mechanism_result": result.model_dump(mode="json"),
        "mechanism_fhir_bundle": bundle,
        "mechanism_compute_audit": [
            {
                "stage": "mechanism_compute_execution",
                "route": "replay",
                "status": "replayed",
                "record_id": record.record_id,
                "compute_signature": record.compute_signature,
                "result_status": result.status,
                "record_provenance": record.provenance,
            }
        ],
        "provider_calls": [
            {
                "provider": provider_name,
                "version": provider_version,
                "stage": "mechanism_result_replay",
                "case_id": state["case"].patient_id,
                "status": "ok",
                "record_id": record.record_id,
                "result_status": result.status,
            }
        ],
        "safety_flags": flags,
        "trace": [
            _trace(
                state,
                "replay_mechanism_result",
                status="replayed",
                result_status=result.status,
                record_id=record.record_id,
            )
        ],
    }


def unavailable_async_mechanism_stage(state: VWDWorkflowState) -> dict[str, Any]:
    """Defensive branch; normal routing never selects it without a subgraph."""

    flags = list(state.get("safety_flags", []))
    flags.append(
        SafetyFlag(
            code="mechanism_async_workflow_unavailable",
            severity="critical",
            message="The async mechanism branch was selected without a configured subworkflow.",
        )
    )
    return {
        "mechanism_compute_status": "failed",
        "mechanism_compute_audit": [
            {
                "stage": "mechanism_compute_execution",
                "route": "async",
                "status": "failed",
                "error": "async_workflow_unavailable",
            }
        ],
        "safety_flags": flags,
        "trace": [_trace(state, "run_mechanism_async", status="failed")],
    }


def capture_async_mechanism_result_stage(
    state: VWDWorkflowState,
    registry: ProtocolRegistry,
    *,
    artifact_root: str | None = None,
) -> dict[str, Any]:
    """Revalidate and map the completed async subgraph output into parent state."""

    flags = list(state.get("safety_flags", []))
    try:
        request = MechanismTaskRequest.model_validate(state.get("request"))
        result = MechanismTaskResult.model_validate(state.get("result"))
        validate_task_request(request, registry)
        validate_task_result(result, request, registry, artifact_root=artifact_root)
        if request.patient_id != state["case"].patient_id:
            raise ValueError("Async result patient does not match the parent case")
        bundle = FHIRBundle.model_validate(state.get("fhir_bundle"))
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
        flags.append(
            SafetyFlag(
                code="mechanism_async_result_invalid",
                severity="critical",
                message=f"Async mechanism result failed parent-graph validation: {error}",
            )
        )
        return {
            "mechanism_compute_status": "failed",
            "mechanism_compute_audit": [
                {
                    "stage": "mechanism_compute_execution",
                    "route": "async",
                    "status": "failed",
                    "error": error,
                }
            ],
            "provider_calls": [
                {
                    "provider": "async_mechanism_subgraph",
                    "version": registry.document.version,
                    "stage": "mechanism_result_ingest",
                    "case_id": state["case"].patient_id,
                    "status": "error",
                    "diagnostics": [error],
                }
            ],
            "safety_flags": flags,
            "trace": [_trace(state, "capture_async_mechanism_result", status="failed")],
        }
    return {
        "mechanism_compute_status": "ingested",
        "result_status": result.status,
        "mechanism_result": result.model_dump(mode="json"),
        "mechanism_fhir_bundle": bundle,
        "mechanism_compute_audit": [
            {
                "stage": "mechanism_compute_execution",
                "route": "async",
                "status": "ingested",
                "task_id": request.task_id,
                "request_digest": request.request_digest,
                "result_status": result.status,
            }
        ],
        "provider_calls": [
            {
                "provider": "async_mechanism_subgraph",
                "version": registry.document.version,
                "stage": "mechanism_result_ingest",
                "case_id": state["case"].patient_id,
                "status": "ok",
                "task_id": request.task_id,
                "result_status": result.status,
            }
        ],
        "safety_flags": flags,
        "trace": [
            _trace(
                state,
                "capture_async_mechanism_result",
                status="ingested",
                result_status=result.status,
                task_id=request.task_id,
            )
        ],
    }


def update_mechanism_hypotheses_stage(
    state: VWDWorkflowState,
    llm_provider: LLMProvider,
    registry: ProtocolRegistry,
) -> dict[str, Any]:
    """Merge compute evidence and apply only validated directional updates."""

    previous = state.get("mechanism_hypotheses_post_acquisition") or state[
        "mechanism_hypotheses"
    ]
    flags = list(state.get("safety_flags", []))
    current_bundle = state.get("fhir_evidence_bundle")
    merged = (
        current_bundle.model_copy(deep=True)
        if isinstance(current_bundle, FHIRBundle)
        else FHIRBundle(type="collection")
    )
    new_refs: set[str] = set()
    incoming = state.get("mechanism_fhir_bundle")
    if incoming is not None:
        try:
            incoming_bundle = (
                incoming if isinstance(incoming, FHIRBundle) else FHIRBundle.model_validate(incoming)
            )
            _merge_bundle(merged, incoming_bundle)
            new_refs = _bundle_reference_ids(incoming_bundle)
        except Exception as exc:
            flags.append(
                SafetyFlag(
                    code="mechanism_fhir_bundle_invalid",
                    severity="critical",
                    message=f"Mechanism FHIR evidence was rejected: {type(exc).__name__}: {exc}",
                )
            )

    seen_refs = sorted(set(state.get("agent_visible_evidence_refs", [])) | new_refs)
    working = dict(state)
    working["fhir_evidence_bundle"] = merged
    working["agent_visible_evidence_refs"] = seen_refs
    evidence = _reasoning_evidence(working)
    allowed = {str(item["resource_id"]) for item in evidence}
    scientific_result_refs = {
        ref
        for ref in new_refs
        if ref.startswith("Observation/") or ref.startswith("DocumentReference/")
    }

    result_status = state.get("result_status")
    assessment: dict[str, Any] = {"supports": [], "contradicts": [], "indeterminate": []}
    result_error: str | None = None
    if result_status == "completed" and state.get("mechanism_result"):
        try:
            result = MechanismTaskResult.model_validate(state["mechanism_result"])
            assessment = result.mechanism_assessment.model_dump(mode="json")
        except Exception as exc:
            result_error = f"{type(exc).__name__}: {exc}"
            result_status = "failed"
            flags.append(
                SafetyFlag(
                    code="mechanism_result_assessment_invalid",
                    severity="critical",
                    message=f"Mechanism assessment was rejected: {result_error}",
                )
            )

    directional_update = result_status == "completed" and bool(
        assessment.get("supports") or assessment.get("contradicts")
    )
    provider_calls: list[dict[str, Any]] = []
    flag: SafetyFlag | None = None
    if directional_update:
        hypotheses, audit, provider_call, flag = _run_hypothesis_revision(
            state=working,
            llm_provider=llm_provider,
            registry=registry,
            revision="post_compute",
            evidence_payload=evidence,
            allowed_evidence_refs=allowed,
            previous=previous,
            mechanism_assessment=assessment,
            result_status="completed",
            new_evidence_refs=scientific_result_refs,
        )
        audit["directional_update_applied"] = True
        provider_calls.append(provider_call)
    else:
        evidence_digest = content_digest(evidence)
        parent_digest = content_digest(previous)
        hypotheses = previous.model_copy(
            deep=True,
            update={
                "revision": "post_compute",
                "registry_digest": registry.digest,
                "evidence_snapshot_digest": evidence_digest,
                "parent_revision_digest": parent_digest,
            },
        )
        hypotheses = validate_hypothesis_set(
            hypotheses,
            case=state["case"],
            registry=registry,
            revision="post_compute",
            allowed_evidence_refs=allowed,
        )
        audit = {
            "stage": "post_compute",
            "provider_invoked": False,
            "directional_update_applied": False,
            "result_status": result_status,
            "mechanism_assessment": assessment,
            "result_validation_error": result_error,
            "reason": (
                "No completed directional mechanism result was available; hypothesis probabilities "
                "and ordering were preserved exactly."
            ),
            "validated_hypotheses": hypotheses.model_dump(mode="json"),
            "registry_digest": registry.digest,
            "evidence_snapshot_digest": evidence_digest,
            "parent_revision_digest": parent_digest,
        }
    if flag is not None:
        flags.append(flag)
    return {
        "fhir_evidence_bundle": merged,
        "agent_visible_evidence_refs": seen_refs,
        "mechanism_hypotheses_post_compute": hypotheses,
        "mechanism_hypotheses": hypotheses,
        "mechanism_hypothesis_audit": [audit],
        "provider_calls": provider_calls,
        "safety_flags": flags,
        "trace": [
            _trace(
                state,
                "update_mechanism_hypotheses",
                result_status=result_status,
                directional_update_applied=directional_update,
                new_evidence_refs=sorted(new_refs),
            )
        ],
    }


def _measurement_comparison_scope(measurement: dict[str, Any]) -> str:
    code = str(measurement.get("code", ""))
    if measurement.get("status") in {"complete_no_go", "unavailable", "not_returned", "failed_qc"}:
        return "unavailable"
    if code.startswith("alphagenome.paired_"):
        return "paired_raw_track"
    if code.startswith("alphagenome.raw_"):
        return "whole_interval_summary"
    if code.startswith("alphagenome."):
        return "gene_mask_scorer"
    reference = measurement.get("matched_reference") or {}
    if isinstance(reference, dict) and reference.get("status") == "available":
        return "case_vs_matched_wt"
    if isinstance(reference, dict) and reference.get("values") is not None:
        return "case_vs_matched_wt"
    if code.startswith("md."):
        return "within_case_only"
    return "case_vs_reference_if_supplied"


def _measurement_modality(measurement: dict[str, Any]) -> str | None:
    value = measurement.get("modality") or measurement.get("output_type")
    return str(value) if value else None


def _computational_evidence_package(
    evidence: list[dict[str, Any]], *, include_manifest: bool = False
) -> list[dict[str, Any]]:
    """Put explicit comparisons before prose without deriving a clinical direction.

    The FHIR Observation remains the source of truth. This is only an Agent-facing
    layout: it recomputes the inventory, groups related AlphaGenome measurements,
    and avoids repeating a legacy raw summary when the richer paired track payload
    is available for the same modality.
    """

    packages: list[dict[str, Any]] = []
    for resource in evidence:
        original = resource.get("measurements")
        if not isinstance(original, list) or not original:
            continue
        measurements = [deepcopy(item) for item in original if isinstance(item, dict)]
        paired_modalities = {
            _measurement_modality(item)
            for item in measurements
            if str(item.get("code", "")).startswith("alphagenome.paired_")
            and item.get("status") == "available"
        }
        detailed: list[dict[str, Any]] = []
        omitted_duplicates: list[dict[str, str]] = []
        for item in measurements:
            code = str(item.get("code", ""))
            modality = _measurement_modality(item)
            if code.startswith("alphagenome.raw_") and modality in paired_modalities:
                paired_code = next(
                    str(candidate.get("code"))
                    for candidate in measurements
                    if str(candidate.get("code", "")).startswith("alphagenome.paired_")
                    and _measurement_modality(candidate) == modality
                    and candidate.get("status") == "available"
                )
                omitted_duplicates.append(
                    {
                        "measurement_code": code,
                        "represented_by": paired_code,
                        "reason": "paired payload contains the same modality with explicit REF/ALT track comparisons",
                    }
                )
                continue
            detailed.append(item)

        def priority(item: dict[str, Any]) -> tuple[int, str]:
            code = str(item.get("code", ""))
            if code.startswith("md."):
                return (0, code)
            if code.startswith("alphagenome.paired_"):
                return (1, code)
            if code.startswith("boltz"):
                return (2, code)
            if code.startswith("alphagenome.raw_"):
                return (3, code)
            return (4, code)

        detailed.sort(key=priority)
        manifest: list[dict[str, Any]] = []
        cards: list[dict[str, Any]] = []
        for item in measurements:
            code = str(item.get("code", ""))
            reference = item.get("matched_reference")
            manifest.append(
                {
                    "measurement_code": code,
                    "modality": _measurement_modality(item),
                    "status": item.get("status", "available"),
                    "comparison_scope": _measurement_comparison_scope(item),
                    "has_case_value": item.get("case_value") is not None,
                    "has_reference_value": isinstance(reference, dict)
                    and (reference.get("values") is not None or reference.get("status") == "available"),
                }
            )
            semantics = (
                item.get("official_semantics")
                or item.get("official_or_pipeline_semantics")
                or item.get("summary_semantics")
            )
            definition = item.get("official_output_definition") or item.get("method_definition")
            if isinstance(definition, dict):
                definition_summary: Any = {
                    key: definition[key]
                    for key in (
                        "meaning", "units", "count_definition", "selection", "simulation_context",
                        "primary_metric", "source",
                    )
                    if key in definition
                }
            else:
                definition_summary = str(definition)[:500] if definition is not None else None
            if not code.startswith("alphagenome."):
                cards.append(
                    {
                        "measurement_code": code,
                        "modality": _measurement_modality(item),
                        "status": item.get("status", "available"),
                        "comparison_scope": _measurement_comparison_scope(item),
                        "official_or_pipeline_semantics": str(semantics)[:700] if semantics is not None else None,
                        "metric_or_method_definition": definition_summary,
                        "exact_values_location": "measurements entry with the same measurement_code",
                    }
                )
        alpha_modalities = sorted(
            {_measurement_modality(item) for item in measurements if str(item.get("code", "")).startswith("alphagenome.")}
            - {None}
        )
        for modality in alpha_modalities:
            related = [item for item in measurements if _measurement_modality(item) == modality]
            available_related = [
                item for item in related if item.get("status", "available") in {"available", "success"}
            ]
            pair_code = next(
                (
                    str(item.get("code")) for item in available_related
                    if str(item.get("code", "")).startswith("alphagenome.paired_")
                ),
                None,
            )
            cards.append(
                {
                    "modality": modality,
                    "available_measurement_codes": [str(item.get("code")) for item in available_related],
                    "available_comparison_scopes": list(
                        dict.fromkeys(_measurement_comparison_scope(item) for item in available_related)
                    ),
                    "paired_comparison_code": pair_code,
                    "exact_semantics_and_values_location": "measurements entries with the listed codes",
                    "selection_note": (
                        "A paired whole-interval summary is not automatically biologically relevant. Select a "
                        "relevant track/region before using its REF/ALT; otherwise use the supplied gene-mask "
                        "scorer and record why the paired summary was not selected."
                        if pair_code else
                        "No available paired REF/ALT track summary was supplied for this modality."
                    ),
                }
            )
        package = {
                "resource_id": resource.get("resource_id"),
                "name": resource.get("name"),
                "inventory_recomputed": {
                    "total_measurements": len(measurements),
                    "detailed_measurements": len(detailed),
                    "duplicate_legacy_summaries_omitted": len(omitted_duplicates),
                    "status_counts": {
                        status: sum(str(item.get("status", "available")) == status for item in measurements)
                        for status in sorted({str(item.get("status", "available")) for item in measurements})
                    },
                },
                "measurement_cards": cards,
                "duplicate_measurement_map": omitted_duplicates,
                "measurements": detailed,
                "components": deepcopy(resource.get("components", [])),
                "code": deepcopy(resource.get("code")),
                "notes": deepcopy(resource.get("notes", [])),
                "metadata": deepcopy(resource.get("metadata", {})),
            }
        if include_manifest:
            package["measurement_manifest"] = manifest
        packages.append(package)
    return packages


def _gap_literature_snapshot(evidence: list[dict[str, Any]]) -> list[dict[str, Any]]:
    snapshot: list[dict[str, Any]] = []
    for item in evidence:
        if not str(item.get("resource_id", "")).startswith("DocumentReference/pubmed-"):
            continue
        metadata = item.get("metadata") or {}
        abstract = str(metadata.get("pub-abstract", "") or "")
        snapshot.append(
            {
                "resource_id": item.get("resource_id"),
                "title": item.get("name") or item.get("value"),
                "abstract": abstract[:2400],
                "variant_specific": metadata.get("pub-variant-specific"),
                "matched_terms": metadata.get("pub-matched-terms"),
                "full_text_available": metadata.get("pub-full-text-available", False),
                "query_used": metadata.get("pub-query-used"),
            }
        )
    return snapshot


def _bundle_resource_refs(bundle: FHIRBundle) -> set[str]:
    return {
        f"{resource.get('resourceType')}/{resource.get('id')}"
        for resource in bundle.resources()
        if resource.get("resourceType") not in {"Provenance", "OperationOutcome"}
        and resource.get("id")
    }


def _bounded_reasoning_evidence_followup(
    state: VWDWorkflowState,
    llm_provider: LLMProvider,
    matrix: EvidenceToolMatrix | None,
) -> tuple[VWDWorkflowState, list[dict[str, Any]], list[dict[str, Any]]]:
    """Allow one neutral literature bridge search before the final report.

    This is intentionally not a diagnosis-seeking loop. It consumes the same
    three-attempt PubMed semantic budget used by acquisition and can execute at
    most one new PubMed query plus a dependent full-text code search.
    """

    if (
        matrix is None
        or isinstance(llm_provider, DeterministicLLMProvider)
        or not bool(getattr(llm_provider, "enable_reasoning_gap_review", False))
    ):
        return state, [], []
    evidence = _reasoning_evidence(state)
    computational = _computational_evidence_package(evidence, include_manifest=True)
    if not computational:
        return state, [], []
    existing_audit = list(state.get("acquisition_agent_log", []))
    pubmed_attempts = sum(
        event.get("tool") == "pubmed_eutils"
        and not event.get("redundant_call_rejected")
        and event.get("tool_status") not in {"rejected", None}
        for event in existing_audit
    )
    existing_queries = {
        " ".join(str((event.get("resolved_arguments") or {}).get("query", "")).casefold().split())
        for event in existing_audit
        if event.get("tool") == "pubmed_eutils"
    } - {""}
    event: dict[str, Any] = {
        "stage": "reasoning_evidence_gap",
        "round": "pre_report",
        "planner_mode": "llm",
        "system_prompt": REASONING_GAP_SYSTEM_PROMPT,
        "pubmed_attempts_used_before": pubmed_attempts,
        "pubmed_attempts_max": 3,
    }
    if pubmed_attempts >= 3:
        event.update({"status": "skipped_budget_exhausted", "tool_output_summary": []})
        working = dict(state)
        working["acquisition_agent_log"] = existing_audit + [event]
        return working, [event], []

    gap_payload = {
        "measurement_resources": [
            {
                "resource_id": item["resource_id"],
                "inventory_recomputed": item["inventory_recomputed"],
                "measurement_manifest": item["measurement_manifest"],
                "measurement_cards": item["measurement_cards"],
            }
            for item in computational
        ],
        "already_acquired_literature": _gap_literature_snapshot(evidence),
        "existing_pubmed_queries": sorted(existing_queries),
        "remaining_pubmed_semantic_attempts": 3 - pubmed_attempts,
    }
    event["user_prompt"] = gap_payload
    provider_calls: list[dict[str, Any]] = []
    try:
        raw_decision = llm_provider.complete_json(
            REASONING_GAP_SYSTEM_PROMPT, json.dumps(gap_payload, ensure_ascii=False)
        )
        event["raw_decision"] = raw_decision
        decision = EvidenceGapDecision.model_validate(raw_decision)
        event["validated_decision"] = decision.model_dump(mode="json")
        provider_calls.append(
            {
                "provider": llm_provider.name,
                "version": llm_provider.version,
                "deployment": getattr(llm_provider, "deployment", None),
                "stage": "reasoning_evidence_gap_planner",
                "case_id": state["case"].patient_id,
                "status": "ok",
                "decision": decision.action,
                "automatic_retry": False,
            }
        )
    except Exception as exc:
        event.update(
            {
                "status": "planner_failed_final_reasoning_continued",
                "error_type": type(exc).__name__,
                "tool_output_summary": [],
            }
        )
        provider_calls.append(
            {
                "provider": llm_provider.name,
                "version": llm_provider.version,
                "deployment": getattr(llm_provider, "deployment", None),
                "stage": "reasoning_evidence_gap_planner",
                "case_id": state["case"].patient_id,
                "status": "error",
                "diagnostics": [f"{type(exc).__name__}: {exc}"],
                "automatic_retry": False,
            }
        )
        working = dict(state)
        working["acquisition_agent_log"] = existing_audit + [event]
        working["provider_calls"] = list(state.get("provider_calls", [])) + provider_calls
        return working, [event], provider_calls

    if decision.action == "ready":
        event.update({"status": "ready", "tool_output_summary": []})
        working = dict(state)
        working["acquisition_agent_log"] = existing_audit + [event]
        working["provider_calls"] = list(state.get("provider_calls", [])) + provider_calls
        return working, [event], provider_calls

    query = " ".join((decision.query or "").split())
    normalized_query = query.casefold()
    target_resource = next(
        (resource for resource in computational if resource["resource_id"] == decision.target_evidence_ref),
        None,
    )
    available_codes = {
        str(entry["measurement_code"])
        for entry in (target_resource or {}).get("measurement_manifest", [])
    }
    unknown_targets = sorted(set(decision.target_measurement_codes) - available_codes)
    if normalized_query in existing_queries or target_resource is None or unknown_targets:
        reason = (
            "duplicate query" if normalized_query in existing_queries
            else "unknown target evidence resource" if target_resource is None
            else f"unknown measurement code(s): {unknown_targets}"
        )
        event.update(
            {
                "status": "search_rejected",
                "tool": "pubmed_eutils",
                "operation": "literature_search",
                "resolved_arguments": {"query": query},
                "redundant_call_rejected": normalized_query in existing_queries,
                "tool_diagnostics": [reason],
                "tool_output_summary": [],
            }
        )
        working = dict(state)
        working["acquisition_agent_log"] = existing_audit + [event]
        working["provider_calls"] = list(state.get("provider_calls", [])) + provider_calls
        return working, [event], provider_calls

    case = state["case"]
    target_query = next(
        (
            str(component.get("valueString"))
            for component in (target_resource or {}).get("components", [])
            if (component.get("code") or {}).get("text") == "query" and component.get("valueString")
        ),
        "",
    )
    first_variant = next(
        (
            variant for variant in case.variants
            if target_query in {str(variant.hgvs_c or ""), str(variant.hgvs_p or "")}
        ),
        case.variants[0] if case.variants else None,
    )
    aliases = list(
        dict.fromkeys(
            str(value)
            for value in ((first_variant.hgvs_c, first_variant.hgvs_p) if first_variant else ())
            if value
        )
    )
    parameters = {
        "query": query,
        "retmax": 5,
        "include_full_text": True,
        "hgvs_c": first_variant.hgvs_c if first_variant else None,
        "hgvs_p": first_variant.hgvs_p if first_variant else None,
        "variant_aliases": aliases,
    }
    bundle = state.get("fhir_evidence_bundle")
    working_bundle = (
        FHIRBundle.model_validate(bundle.model_dump(mode="json"))
        if isinstance(bundle, FHIRBundle)
        else FHIRBundle(type="collection")
    )
    response = matrix.registry.invoke(
        "pubmed_eutils",
        ToolRequest(
            operation="literature_search",
            patient_id=case.patient_id,
            variant_id=first_variant.source_row_id if first_variant else f"{case.patient_id}_VARIANT_1",
            parameters=parameters,
            input=working_bundle,
        ),
    )
    _merge_bundle(working_bundle, response.output)
    new_refs = _bundle_resource_refs(response.output)
    event.update(
        {
            "tool": "pubmed_eutils",
            "operation": "literature_search",
            "resolved_arguments": parameters,
            "tool_status": response.status,
            "status": "search_executed",
            "redundant_call_rejected": False,
            "tool_diagnostics": response.diagnostics,
            "tool_output_summary": summarize_fhir_bundle(response.output, max_text=2200),
            "tool_output_bundle": response.output.model_dump(mode="json"),
        }
    )
    provider_calls.append(
        {
            "provider": response.tool,
            "version": getattr(matrix.registry.tools.get(response.tool), "version", None),
            "stage": "reasoning_evidence_gap_tool",
            "operation": response.operation,
            "case_id": case.patient_id,
            "variant_id": first_variant.source_row_id if first_variant else None,
            "status": response.status,
            "cache_hit": response.cache_hit,
            "diagnostics": response.diagnostics,
        }
    )

    full_text_available = any(
        any(
            str(extension.get("url", "")).endswith("pub-full-text")
            and bool(str(extension.get("valueString", "") or "").strip())
            for extension in resource.get("extension", [])
        )
        for resource in response.output.resources("DocumentReference")
    )
    full_text_attempts = sum(
        item.get("tool") == "pubmed_full_text_search"
        and not item.get("redundant_call_rejected")
        and item.get("tool_status") not in {"rejected", None}
        for item in existing_audit
    )
    if full_text_available and full_text_attempts < 3:
        terms = list(dict.fromkeys(aliases + decision.full_text_terms))
        excerpt_response = matrix.registry.invoke(
            "pubmed_full_text_search",
            ToolRequest(
                operation="full_text_search",
                patient_id=case.patient_id,
                variant_id=first_variant.source_row_id if first_variant else f"{case.patient_id}_VARIANT_1",
                parameters={
                    "variant_terms": aliases,
                    "terms": terms,
                    "max_excerpts": 6,
                    "context_before_chars": 600,
                    "context_after_chars": 900,
                    "variant_link_radius": 1500,
                },
                input=response.output,
            ),
        )
        _merge_bundle(working_bundle, excerpt_response.output)
        new_refs.update(_bundle_resource_refs(excerpt_response.output))
        excerpt_event = {
            "stage": "reasoning_evidence_gap",
            "round": "pre_report_full_text",
            "variant_id": first_variant.source_row_id if first_variant else None,
            "planner_mode": "dependent_code_search",
            "tool": "pubmed_full_text_search",
            "operation": "full_text_search",
            "resolved_arguments": {
                "variant_terms": aliases,
                "terms": terms,
                "max_excerpts": 6,
            },
            "tool_status": excerpt_response.status,
            "redundant_call_rejected": False,
            "tool_diagnostics": excerpt_response.diagnostics,
            "tool_output_summary": summarize_fhir_bundle(excerpt_response.output, max_text=4000),
            "tool_output_bundle": excerpt_response.output.model_dump(mode="json"),
        }
        provider_calls.append(
            {
                "provider": excerpt_response.tool,
                "version": getattr(matrix.registry.tools.get(excerpt_response.tool), "version", None),
                "stage": "reasoning_evidence_gap_tool",
                "operation": excerpt_response.operation,
                "case_id": case.patient_id,
                "variant_id": first_variant.source_row_id if first_variant else None,
                "status": excerpt_response.status,
                "cache_hit": excerpt_response.cache_hit,
                "diagnostics": excerpt_response.diagnostics,
            }
        )
        gap_events = [event, excerpt_event]
    else:
        gap_events = [event]

    working = dict(state)
    working["fhir_evidence_bundle"] = working_bundle
    working["agent_visible_evidence_refs"] = sorted(
        set(state.get("agent_visible_evidence_refs", [])) | new_refs
    )
    working["acquisition_agent_log"] = existing_audit + gap_events
    working["provider_calls"] = list(state.get("provider_calls", [])) + provider_calls
    return working, gap_events, provider_calls


def reasoning_and_report_stage(
    state: VWDWorkflowState,
    llm_provider: LLMProvider,
    matrix: EvidenceToolMatrix | None = None,
) -> dict[str, Any]:
    """Final stage: integrate evidence and produce one strict doctor-facing report."""

    working_state, gap_audit, gap_provider_calls = _bounded_reasoning_evidence_followup(
        state, llm_provider, matrix
    )
    evidence = _reasoning_evidence(working_state)
    computational_evidence = _computational_evidence_package(evidence)
    prompt_payload = {
        "stage": "mechanism_reasoning_and_report",
        "dataset_contract": (
            "This is the complete case-local evidence snapshot supplied for this run. "
            "No additional second-level results will arrive during this run; recommend tests if useful, "
            "but make the current mechanism/subtype judgment now and do not emit a wait action."
        ),
        "case": working_state["case"].model_dump(mode="json"),
        "derived_metrics": {"vwf_activity_antigen_ratio": working_state.get("vwf_act_ag_ratio")},
        "fhir_evidence": [item for item in evidence if not item.get("measurements")],
        "computational_evidence": computational_evidence,
        "acquisition_summary": [
            {
                "round": event.get("round"),
                "variant_id": event.get("variant_id"),
                "tool": event.get("tool"),
                "operation": event.get("operation"),
                "arguments": event.get("resolved_arguments"),
                "rationale": (event.get("validated_decision") or {}).get("rationale"),
                "hypothesis_ids": (event.get("validated_decision") or {}).get(
                    "hypothesis_ids", []
                ),
                "evidence_goal": (event.get("validated_decision") or {}).get(
                    "evidence_goal", "baseline"
                ),
                "expected_discriminator": (event.get("validated_decision") or {}).get(
                    "expected_discriminator"
                ),
                "status": event.get("tool_status"),
                "result_resource_ids": [
                    item.get("resource_id") for item in event.get("tool_output_summary", [])
                ],
            }
            for event in working_state.get("acquisition_agent_log", [])
        ],
        "tool_failures_are_missing_not_benign": [
            call
            for call in working_state.get("provider_calls", [])
            if call.get("stage") == "acquisition_tool" and call.get("status") in {"error", "not_found", "disabled"}
        ],
        "acquisition_status": {
            "complete": working_state.get("acquisition_complete", False),
            "safety_flags": [flag.model_dump(mode="json") for flag in working_state.get("safety_flags", [])],
        },
        "mechanism_hypothesis_history": {
            "initial": (
                working_state["mechanism_hypotheses_initial"].model_dump(mode="json")
                if working_state.get("mechanism_hypotheses_initial")
                else None
            ),
            "post_acquisition": (
                working_state["mechanism_hypotheses_post_acquisition"].model_dump(
                    mode="json"
                )
                if working_state.get("mechanism_hypotheses_post_acquisition")
                else None
            ),
            "post_compute": (
                working_state["mechanism_hypotheses_post_compute"].model_dump(mode="json")
                if working_state.get("mechanism_hypotheses_post_compute")
                else None
            ),
        },
        "mechanism_compute_context": {
            "scientific_decision": (
                working_state["mechanism_compute_decision"].model_dump(mode="json")
                if working_state.get("mechanism_compute_decision")
                else None
            ),
            "execution_route": working_state.get("mechanism_compute_route"),
            "execution_status": working_state.get("mechanism_compute_status"),
            "result_status": working_state.get("result_status"),
        },
        "hypothesis_interpretation_boundary": (
            "Hypothesis rankings are provisional reasoning state, not independent evidence and not a "
            "clinical answer key. Cite only supplied FHIR resources for factual claims. A skipped, "
            "missing, failed, inconclusive, or indeterminate compute result cannot be interpreted as "
            "support for or against a mechanism."
        ),
    }
    user_prompt = json.dumps(prompt_payload, ensure_ascii=False)
    raw_result: dict[str, Any] = {}
    normalized_raw_result: dict[str, Any] = {}
    deterministic_reference_repairs: list[dict[str, str]] = []
    raw_repair_result: dict[str, Any] | None = None
    validation_error: str | None = None
    initial_validation_error: str | None = None
    fallback_used = False
    repair_used = False
    active_provider = llm_provider
    try:
        raw_result = llm_provider.complete_json(REASONING_SYSTEM_PROMPT, user_prompt)
        normalized_raw_result, deterministic_reference_repairs = _normalize_reference_aliases(
            raw_result, evidence
        )
        result = MechanismReasoningOutput.model_validate(normalized_raw_result)
        _validate_reasoning_references(result, evidence)
    except Exception as exc:
        initial_validation_error = f"{type(exc).__name__}: {exc}"
        validation_error = initial_validation_error
        # A repair is allowed only after the provider returned a concrete draft.
        # Transport/truncation exceptions remain single-shot to avoid an implicit
        # second paid clinical-reasoning request.
        if raw_result and not isinstance(llm_provider, DeterministicLLMProvider):
            repair_payload = {
                "validation_error": initial_validation_error,
                "allowed_fhir_references": [item["resource_id"] for item in evidence],
                "required_computational_references": [
                    item["resource_id"] for item in computational_evidence
                ],
                # A repair may need to restore an omitted resource. Supplying only
                # the reference whitelist made that impossible without fabricating
                # its values, especially in multi-variant cases.
                "required_computational_evidence": computational_evidence,
                "field_semantics": {
                    "modality_assessments.comparison_scope": [
                        "gene_mask_scorer",
                        "paired_raw_track",
                        "whole_interval_summary",
                        "mixed",
                        "unavailable",
                    ],
                    "md_layer_assessments.comparison_kind": [
                        "case_vs_matched_wt",
                        "within_case_only",
                        "unavailable",
                    ],
                },
                "draft_json": normalized_raw_result or raw_result,
                "required_schema": MechanismReasoningOutput.model_json_schema(),
            }
            try:
                raw_repair_result = llm_provider.complete_json(
                    REASONING_REPAIR_SYSTEM_PROMPT,
                    json.dumps(repair_payload, ensure_ascii=False),
                )
                result = MechanismReasoningOutput.model_validate(raw_repair_result)
                _validate_reasoning_references(result, evidence)
                repair_used = True
                validation_error = None
            except Exception as repair_exc:
                validation_error = (
                    f"initial={initial_validation_error}; repair={type(repair_exc).__name__}: {repair_exc}"
                )
        if validation_error:
            fallback_used = True
            active_provider = DeterministicLLMProvider()
            result = _deterministic_reasoning_fallback(working_state, evidence, validation_error)

    from .evidence_quality import check_evidence_contract
    evidence_contract_issues = check_evidence_contract(result, evidence)
    # A single evidence-grounded check within stage 3, never a loop seeking a diagnosis.
    # Preserve the original draft and every issue even when the review improves them.
    pre_review_result = result.model_dump(mode="json")
    provider_draft = raw_repair_result if repair_used and raw_repair_result is not None else normalized_raw_result
    # Preserve the exact archived draft shape for providers written against the
    # previous optional audit fields; current prompts explicitly return this key.
    if "md_layer_assessments" not in provider_draft and not pre_review_result["md_layer_assessments"]:
        pre_review_result.pop("md_layer_assessments")
    pre_review_issues = list(evidence_contract_issues)
    evidence_review = None
    if evidence_contract_issues and not fallback_used and not isinstance(llm_provider, DeterministicLLMProvider):
        review_instruction = (
            "Audit the supplied draft against the same supplied evidence, then return the complete JSON report. "
            "Address the listed evidence-contract issues without inventing excerpts or references. "
            "For each experimental claim verify its subject, system, outcome and negation in the passage, "
            "not the title. Distinguish findings for the queried variant from other variants. "
            "For numerical claims check units, reference intervals and paired comparison scope; "
            "absence of calibration is not a validated normal range. Separate observed model differences "
            "from the sourced bridge to a functional hypothesis and from clinical classification. "
            "For each missing bridge either acquire no new fact and label an unvalidated hypothesis with "
            "an alternative, or cite a supporting passage already supplied. Keep a current relative judgment; "
            "do not force a change or preserve a conclusion contradicted by evidence. "
            "This is one bounded review, with no expected diagnosis, GT, or further retries. "
            "Return all required fields, keep the report under 900 words, and do not give hidden reasoning."
        )
        review_payload = {"evidence_snapshot": prompt_payload, "draft": pre_review_result,
                          "contract_issues": pre_review_issues, "review_instruction": review_instruction}
        evidence_review = {"system_prompt": REASONING_SYSTEM_PROMPT, "user_prompt": review_payload,
                           "status": "started", "attempts": 1}
        try:
            reviewed_raw = llm_provider.complete_json(REASONING_SYSTEM_PROMPT, json.dumps(review_payload, ensure_ascii=False))
            evidence_review["raw_provider_response"] = reviewed_raw
            reviewed_normalized, aliases = _normalize_reference_aliases(reviewed_raw, evidence)
            reviewed_result = MechanismReasoningOutput.model_validate(reviewed_normalized)
            _validate_reasoning_references(reviewed_result, evidence)
            reviewed_issues = check_evidence_contract(reviewed_result, evidence)
            evidence_review.update({"status": "ok", "reference_repairs": aliases, "remaining_issues": reviewed_issues})
            result = reviewed_result
            evidence_contract_issues = reviewed_issues
        except Exception as review_exc:
            evidence_review.update({"status": "failed_original_preserved", "error_type": type(review_exc).__name__})
    assessments = result.subtype_assessments
    candidates = [assessment.subtype for assessment in assessments]
    tendencies = [
        SubtypeTendency(
            subtype_label=assessment.subtype,
            score={"low": 1.0, "moderate": 2.0, "high": 3.0}[assessment.confidence],
            confidence="moderate" if assessment.confidence in {"moderate", "high"} else "low",
            rationale=assessment.interpretation,
            evidence_refs=assessment.evidence_refs,
        )
        for assessment in assessments
    ]
    actions = [
        ClinicalAction(
            action_code=step.action_code,
            rank=step.priority,
            status="recommended",
            availability="unknown",
            clinical_hypothesis=candidates or ["unresolved"],
            expected_discriminator=step.rationale,
            rationale=step.rationale,
            provenance=step.evidence_refs + [f"llm:{active_provider.name}"],
        )
        for step in result.recommended_next_steps
    ]
    flags = list(working_state.get("safety_flags", []))
    if evidence_contract_issues:
        flags.append(SafetyFlag(code="evidence_contract_review_required", severity="warning",
                               message="Evidence checks need review: " + ", ".join(sorted({i["code"] for i in evidence_contract_issues}))))
    if validation_error:
        flags.append(
            SafetyFlag(
                code="llm_json_fallback",
                severity="warning",
                message=f"Reasoning-agent output failed strict validation: {validation_error}",
            )
        )
    limitations = [flag.message for flag in flags]
    final = FinalClinicalPackage(
        patient_id=working_state["case"].patient_id,
        candidate_subtypes=candidates or ["unresolved"],
        confidence=result.overall_confidence,
        opinion=result.report_markdown,
        abstention=result.abstention,
        expert_review_required=result.expert_review_required,
        recommended_actions=actions,
        subtype_tendencies=tendencies,
        subtype_assessments=assessments,
        computational_assessments=result.computational_assessments,
        modality_assessments=result.modality_assessments,
        md_layer_assessments=result.md_layer_assessments,
        supporting_evidence=result.supporting_evidence_refs,
        contradicting_evidence=result.contradicting_evidence_refs,
        missing_information=working_state.get("missing_critical_fields", []) + result.missing_information,
        limitations=limitations,
        provenance=[
            "workflow:vwd_hypothesis_guided_agent_v2",
            "reference:ASH-ISTH-NHF-WFH-VWD-diagnosis-2021",
            "reference:ISTH-BAT-normal-range-2014",
            f"llm:{active_provider.name}" + ("_fallback" if fallback_used else ""),
        ],
        mechanism_hypotheses_initial=working_state.get("mechanism_hypotheses_initial"),
        mechanism_hypotheses_final=working_state.get("mechanism_hypotheses"),
        mechanism_compute_decision=working_state.get("mechanism_compute_decision"),
    )
    reasoning_audit = {
        "stage": "reasoning_and_report",
        "system_prompt": REASONING_SYSTEM_PROMPT,
        "user_prompt": prompt_payload,
        "raw_provider_response": raw_result,
        "deterministic_reference_repairs": deterministic_reference_repairs,
        "normalized_provider_response": normalized_raw_result if deterministic_reference_repairs else None,
        "initial_validation_error": initial_validation_error,
        "repair_system_prompt": REASONING_REPAIR_SYSTEM_PROMPT if initial_validation_error else None,
        "raw_repair_response": raw_repair_result,
        "repair_used": repair_used,
        "validated_response": result.model_dump(mode="json"),
        "validation_error": validation_error,
        "fallback_used": fallback_used,
        "evidence_contract_issues": evidence_contract_issues,
        "pre_evidence_review_response": pre_review_result,
        "pre_evidence_review_issues": pre_review_issues,
        "evidence_review": evidence_review,
        "evidence_checks": result.evidence_checks,
        "clinical_content_verified": False,
        "last_request_transport_events": getattr(llm_provider, "last_transport_events", []),
        "bounded_evidence_followup": gap_audit,
    }
    provider_call = {
        "provider": active_provider.name,
        "version": active_provider.version,
        "deployment": getattr(active_provider, "deployment", None),
        "stage": "reasoning_and_report",
        "case_id": working_state["case"].patient_id,
        "status": "fallback" if fallback_used else "ok",
        "strict_schema_valid": not fallback_used,
        "diagnostics": [validation_error] if validation_error else [],
        "automatic_retry": False,
    }
    reasoning_provider_calls: list[dict[str, Any]] = list(gap_provider_calls)
    if evidence_review:
        reasoning_provider_calls.append({"provider": llm_provider.name, "version": llm_provider.version,
            "deployment": getattr(llm_provider, "deployment", None), "stage": "reasoning_evidence_review",
            "case_id": working_state["case"].patient_id, "status": evidence_review["status"],
            "automatic_retry": False, "attempts": 1})
    if initial_validation_error:
        reasoning_provider_calls.append(
            {
                "provider": llm_provider.name,
                "version": llm_provider.version,
                "deployment": getattr(llm_provider, "deployment", None),
                "stage": "reasoning_and_report",
                "case_id": working_state["case"].patient_id,
                "status": "invalid_json_contract",
                "strict_schema_valid": False,
                "diagnostics": [initial_validation_error] if initial_validation_error else [],
                "automatic_retry": False,
            }
        )
    if repair_used:
        reasoning_provider_calls.append(
            {
                "provider": llm_provider.name,
                "version": llm_provider.version,
                "deployment": getattr(llm_provider, "deployment", None),
                "stage": "reasoning_contract_repair",
                "case_id": working_state["case"].patient_id,
                "status": "ok",
                "strict_schema_valid": True,
                "diagnostics": [initial_validation_error] if initial_validation_error else [],
                "automatic_retry": False,
            }
        )
    reasoning_provider_calls.append(provider_call)
    return {
        "candidate_subtypes": candidates,
        "subtype_tendencies": tendencies,
        "subtype_assessments": assessments,
        "recommended_actions": actions,
        "llm_summary": result.report_markdown,
        "llm_provider": active_provider.name + ("_fallback" if fallback_used else ""),
        "reasoning_agent_audit": reasoning_audit,
        "safety_flags": flags,
        "provider_calls": reasoning_provider_calls,
        "acquisition_agent_log": working_state.get("acquisition_agent_log", []),
        "fhir_evidence_bundle": working_state.get("fhir_evidence_bundle"),
        "agent_visible_evidence_refs": working_state.get("agent_visible_evidence_refs", []),
        "final_opinion": final,
        "status": "completed",
        "trace": [
            _trace(
                state,
                "integrate_reasoning_and_report",
                provider=active_provider.name,
                fallback=fallback_used,
                candidate_subtypes=candidates,
                confidence=result.overall_confidence,
                abstention=result.abstention,
            )
        ],
    }


def build_hypothesis_guided_workflow(
    llm_provider: LLMProvider,
    evidence_tool_matrix: EvidenceToolMatrix | None = None,
    computational_panel_provider: LocalComputationalPanelProvider | None = None,
    mechanism_execution_mode: Literal["skip", "replay", "async"] = "skip",
    mechanism_result_provider: JSONMechanismResultBank | Any | None = None,
    mechanism_async_workflow: Any | None = None,
    mechanism_registry_path: str = str(DEFAULT_REGISTRY_PATH),
    mechanism_artifact_root: str | None = None,
    checkpointer: Any | None = None,
) -> Any:
    """Build the label-blind, hypothesis-guided clinical workflow.

    The scientific compute policy is always executed.  ``mechanism_execution_mode``
    controls only what happens after a compute decision, so replay-bank coverage or
    async infrastructure cannot influence the policy decision being evaluated.
    """

    registry = ProtocolRegistry.load(mechanism_registry_path)
    provider_registry = getattr(mechanism_result_provider, "registry", None)
    if provider_registry is not None and provider_registry.digest != registry.digest:
        raise ValueError("Mechanism result provider and workflow use different registry snapshots")
    graph = StateGraph(VWDWorkflowState)
    graph.add_node(
        "prepare_input",
        lambda state: prepare_input_stage(state, computational_panel_provider),
    )
    graph.add_node(
        "propose_mechanism_hypotheses",
        lambda state: propose_mechanism_hypotheses_stage(state, llm_provider, registry),
    )
    graph.add_node(
        "acquire_evidence",
        lambda state: acquisition_stage(state, llm_provider, evidence_tool_matrix),
    )
    graph.add_node(
        "reassess_mechanism_hypotheses",
        lambda state: reassess_mechanism_hypotheses_stage(state, llm_provider, registry),
    )
    graph.add_node(
        "plan_mechanism_compute",
        lambda state: plan_mechanism_compute_stage(
            state,
            llm_provider,
            registry,
            execution_mode=mechanism_execution_mode,
            result_provider=mechanism_result_provider,
            async_workflow=mechanism_async_workflow,
        ),
    )
    graph.add_node("skip_mechanism_compute", skip_mechanism_compute_stage)
    graph.add_node(
        "replay_mechanism_result",
        lambda state: replay_mechanism_result_stage(
            state, mechanism_result_provider, registry
        ),
    )
    graph.add_node(
        "run_mechanism_async",
        mechanism_async_workflow
        if mechanism_async_workflow is not None
        else unavailable_async_mechanism_stage,
    )
    graph.add_node(
        "capture_async_mechanism_result",
        lambda state: capture_async_mechanism_result_stage(
            state, registry, artifact_root=mechanism_artifact_root
        ),
    )
    graph.add_node(
        "update_mechanism_hypotheses",
        lambda state: update_mechanism_hypotheses_stage(state, llm_provider, registry),
    )
    graph.add_node(
        "integrate_reasoning_and_report",
        lambda state: reasoning_and_report_stage(state, llm_provider, evidence_tool_matrix),
    )
    graph.add_edge(START, "prepare_input")
    graph.add_edge("prepare_input", "propose_mechanism_hypotheses")
    graph.add_edge("propose_mechanism_hypotheses", "acquire_evidence")
    graph.add_edge("acquire_evidence", "reassess_mechanism_hypotheses")
    graph.add_edge("reassess_mechanism_hypotheses", "plan_mechanism_compute")
    graph.add_conditional_edges(
        "plan_mechanism_compute",
        lambda state: state["mechanism_compute_route"],
        {
            "skip": "skip_mechanism_compute",
            "replay": "replay_mechanism_result",
            "async": "run_mechanism_async",
        },
    )
    graph.add_edge("skip_mechanism_compute", "update_mechanism_hypotheses")
    graph.add_edge("replay_mechanism_result", "update_mechanism_hypotheses")
    graph.add_edge("run_mechanism_async", "capture_async_mechanism_result")
    graph.add_edge("capture_async_mechanism_result", "update_mechanism_hypotheses")
    graph.add_edge("update_mechanism_hypotheses", "integrate_reasoning_and_report")
    graph.add_edge("integrate_reasoning_and_report", END)
    return graph.compile(checkpointer=checkpointer)


def build_three_stage_workflow(
    llm_provider: LLMProvider,
    evidence_tool_matrix: EvidenceToolMatrix | None = None,
    computational_panel_provider: LocalComputationalPanelProvider | None = None,
    checkpointer: Any | None = None,
    **kwargs: Any,
) -> Any:
    """Backward-compatible entry point for the superseding v2 graph."""

    return build_hypothesis_guided_workflow(
        llm_provider,
        evidence_tool_matrix=evidence_tool_matrix,
        computational_panel_provider=computational_panel_provider,
        checkpointer=checkpointer,
        **kwargs,
    )


def _reasoning_evidence(state: VWDWorkflowState) -> list[dict[str, Any]]:
    bundle = state.get("fhir_evidence_bundle")
    if not isinstance(bundle, FHIRBundle):
        return []
    seen = set(state.get("agent_visible_evidence_refs", []))
    selected = FHIRBundle(type="collection")
    for entry in bundle.entry:
        resource = entry.get("resource", {})
        resource_type = str(resource.get("resourceType", ""))
        ref = f"{resource_type}/{resource.get('id')}"
        name = str((resource.get("code") or {}).get("text", "")).casefold()
        is_patient_input = resource_type == "Patient" or (
            resource_type == "Observation" and "computational" not in name and not name.startswith("pubmed")
        )
        if is_patient_input or ref in seen:
            selected.entry.append(entry)
    return summarize_fhir_bundle(selected, max_text=12000)


def _validate_reasoning_references(
    result: MechanismReasoningOutput,
    evidence: list[dict[str, Any]],
) -> None:
    available = {item["resource_id"] for item in evidence}
    cited = set(result.supporting_evidence_refs) | set(result.contradicting_evidence_refs)
    for assessment in result.subtype_assessments:
        cited.update(assessment.evidence_refs)
        cited.update(assessment.counterevidence_refs)
    for assessment in result.computational_assessments:
        cited.add(assessment.evidence_ref)
    for assessment in result.modality_assessments:
        cited.add(assessment.evidence_ref)
    for assessment in result.md_layer_assessments:
        cited.add(assessment.evidence_ref)
        cited.update(assessment.bridge_evidence_refs)
    for step in result.recommended_next_steps:
        cited.update(step.evidence_refs)
    # Only bracketed report tokens are citations. Plain prose such as
    # "patient/variant" must not be mistaken for a FHIR reference.
    for bracket in re.findall(r"\[([^\]]+)\]", result.report_markdown):
        cited.update(
            re.findall(
                r"\b(?:Patient|Observation|DocumentReference|DiagnosticReport|ServiceRequest|OperationOutcome)/[A-Za-z0-9_.-]+",
                bracket,
            )
        )
    unknown = sorted(cited - available)
    opaque_bracket_refs = sorted(
        {
            token.strip()
            for bracket in re.findall(r"\[([^\]]+)\]", result.report_markdown)
            for token in bracket.split(",")
            if token.strip().startswith("EVAL-")
        }
    )
    unknown.extend(ref for ref in opaque_bracket_refs if ref not in unknown)
    if unknown:
        raise ValueError(f"Reasoning output cited unknown FHIR resources: {unknown}")
    if evidence and not result.abstention and not result.supporting_evidence_refs:
        raise ValueError("Non-abstaining reasoning output requires explicit supporting_evidence_refs")
    computational_refs = {
        item["resource_id"]
        for item in evidence
        if (
            "computational result" in str(item.get("name", "")).casefold()
            or (
                item.get("type") == "Observation"
                and "computational" in str(item.get("name", "")).casefold()
            )
        )
    }
    assessed_refs = [assessment.evidence_ref for assessment in result.computational_assessments]
    if len(assessed_refs) != len(set(assessed_refs)):
        raise ValueError("Each computational evidence resource must be assessed exactly once")
    missing_assessments = sorted(computational_refs - set(assessed_refs))
    extra_assessments = sorted(set(assessed_refs) - computational_refs)
    if missing_assessments or extra_assessments:
        raise ValueError(
            "Computational assessment coverage mismatch: "
            f"missing={missing_assessments}, non_computational={extra_assessments}"
        )
    assessments_by_ref = {
        assessment.evidence_ref: assessment
        for assessment in result.computational_assessments
    }
    for item in evidence:
        notes = [note for note in item.get("notes", []) if isinstance(note, dict)]
        protocol_note = next(
            (
                note
                for note in notes
                if isinstance(note.get("mechanism_assessment"), dict)
            ),
            None,
        )
        if protocol_note is None:
            continue
        target_codes = [
            str(coding.get("code"))
            for coding in (item.get("code") or {}).get("coding", [])
            if coding.get("code")
        ]
        if not target_codes:
            raise ValueError(
                f"Protocol mechanism result lacks a coded target: {item['resource_id']}"
            )
        target = target_codes[0]
        protocol_assessment = protocol_note["mechanism_assessment"]
        if target in (protocol_assessment.get("supports") or []):
            expected_signal = "supports"
        elif target in (protocol_assessment.get("contradicts") or []):
            expected_signal = "contradicts"
        elif target in (protocol_assessment.get("indeterminate") or []):
            expected_signal = "context_only"
        else:
            raise ValueError(
                f"Protocol mechanism result does not classify its coded target {target}: "
                f"{item['resource_id']}"
            )
        reported = assessments_by_ref.get(str(item["resource_id"]))
        if reported is None:
            continue
        if reported.signal_assessment != expected_signal:
            raise ValueError(
                "Final report direction conflicts with the validated protocol assessment for "
                f"{item['resource_id']}: expected {expected_signal}, received "
                f"{reported.signal_assessment}"
            )
        if target not in reported.affected_mechanisms:
            raise ValueError(
                f"Final report omitted coded target {target} from affected_mechanisms for "
                f"{item['resource_id']}"
            )


def _normalize_reference_aliases(
    raw_result: dict[str, Any],
    evidence: list[dict[str, Any]],
) -> tuple[dict[str, Any], list[dict[str, str]]]:
    """Repair only uniquely obvious FHIR-ID typos before contract validation."""

    available = {str(item["resource_id"]) for item in evidence}
    encoded = json.dumps(raw_result, ensure_ascii=False)
    referenced = set(
        re.findall(
            r"\b(?:Patient|Observation|DocumentReference|DiagnosticReport|ServiceRequest|OperationOutcome)/[A-Za-z0-9_.-]+",
            encoded,
        )
    )
    repairs: list[dict[str, str]] = []
    for unknown in sorted(referenced - available):
        resource_type = unknown.split("/", 1)[0]
        candidates = [ref for ref in available if ref.startswith(resource_type + "/")]
        scored = sorted(
            ((SequenceMatcher(None, unknown, candidate).ratio(), candidate) for candidate in candidates),
            reverse=True,
        )
        if not scored or scored[0][0] < 0.92:
            continue
        if len(scored) > 1 and scored[0][0] - scored[1][0] < 0.04:
            continue
        replacement = scored[0][1]
        encoded = encoded.replace(unknown, replacement)
        repairs.append({"from": unknown, "to": replacement})
    return json.loads(encoded), repairs


def _deterministic_reasoning_fallback(
    state: VWDWorkflowState,
    evidence: list[dict[str, Any]],
    diagnostic: str | None,
) -> MechanismReasoningOutput:
    clinical_refs = [
        item["resource_id"]
        for item in evidence
        if item.get("type") == "Observation" and "computational" not in str(item.get("name", "")).casefold()
    ]
    refs = clinical_refs[:4]
    ref_text = " ".join(f"[{ref}]" for ref in refs)
    return MechanismReasoningOutput.model_validate(
        {
            "report_markdown": (
                "## Evidence integration unavailable\n\n"
                f"The structured case observations were preserved {ref_text}. "
                "The reasoning-agent response did not pass the strict output contract, so no subtype "
                "or mechanism preference is asserted. Expert review is required."
            ),
            "subtype_assessments": [],
            "computational_assessments": [],
            "overall_confidence": "low",
            "abstention": True,
            "expert_review_required": True,
            "supporting_evidence_refs": refs,
            "contradicting_evidence_refs": [],
            "missing_information": [
                "Valid structured reasoning-agent output",
                diagnostic or "unspecified reasoning validation failure",
            ],
            "recommended_next_steps": [
                {
                    "action_code": "EXPERT_REVIEW",
                    "priority": 1,
                    "rationale": "Review the evidence after the automated reasoning output failed validation.",
                    "evidence_refs": refs,
                }
            ],
        }
    )


def _merge_bundle(target: FHIRBundle, source: FHIRBundle) -> None:
    existing = {
        (entry.get("resource", {}).get("resourceType"), entry.get("resource", {}).get("id"))
        for entry in target.entry
    }
    for entry in source.entry:
        resource = entry.get("resource", {})
        key = (resource.get("resourceType"), resource.get("id"))
        if key not in existing:
            target.entry.append(entry)
            existing.add(key)
