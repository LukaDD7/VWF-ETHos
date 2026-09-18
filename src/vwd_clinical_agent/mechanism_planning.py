"""Mechanism-hypothesis and value-of-information utilities.

The functions in this module are deliberately deterministic and side-effect
free.  LLM calls remain in ``workflow_v1`` so every provider interaction is
archived at the LangGraph node that made it.  This module validates that an
agent's proposal stays inside the versioned mechanism registry and converts a
scientific compute decision into the existing immutable TaskProposal contract.
"""

from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import re
from typing import Any, Iterable

from .mechanistic_tasks import (
    MechanismTaskRequest,
    MechanismTaskResult,
    DecisionContext,
    ProtocolRegistry,
    TaskProposal,
    VariantSpec,
    content_digest,
    create_task_request,
    result_to_fhir_bundle,
    validate_task_request,
    validate_task_result,
)
from .schemas import (
    MechanismComputeDecision,
    MechanismHypothesis,
    MechanismHypothesisSet,
    MechanismReplayRecord,
    PatientCase,
    VariantContext,
)
from .tools.fhir import FHIRBundle
from .tools.variant_context import DOMAINS


_DOMAIN_ALIASES = {
    "VWFA1": "A1",
    "VWFA2": "A2",
    "VWFA3": "A3",
    "VWFD2": "D2",
    "VWFD3": "D3",
    "VWFD4": "D4",
    "CTCK": "CK",
}


def registry_hypothesis_catalog(registry: ProtocolRegistry) -> list[dict[str, Any]]:
    """Return the explicit mechanism ontology visible to the hypothesis agent."""

    return [
        {
            "mechanism_id": item.mechanism_id,
            "subtype_targets": item.subtype_targets,
            "applicable_domains": item.applicable_domains,
            "applicable_variant_classes": item.applicable_variant_classes,
            "causal_chain": item.causal_chain,
            "experimental_endpoint": item.experimental_endpoint,
            "computational_observability": item.computational_observability,
            "allowed_protocols": item.allowed_protocols,
            "limitations": item.limitations,
        }
        for item in registry.document.mechanisms
    ]


def validate_hypothesis_set(
    value: MechanismHypothesisSet | dict[str, Any],
    *,
    case: PatientCase,
    registry: ProtocolRegistry,
    revision: str,
    allowed_evidence_refs: set[str] | None = None,
) -> MechanismHypothesisSet:
    """Validate schema, registry membership, case locality and revision."""

    hypotheses = MechanismHypothesisSet.model_validate(value)
    if hypotheses.revision != revision:
        raise ValueError(
            f"Expected mechanism-hypothesis revision {revision!r}, received {hypotheses.revision!r}"
        )
    known_mechanisms = set(registry.mechanisms)
    case_variant_ids = {item.source_row_id for item in case.variants}
    if not case_variant_ids:
        raise ValueError("Mechanism hypotheses require at least one case variant")
    seen_mechanisms: set[str] = set()
    for hypothesis in hypotheses.hypotheses:
        if hypothesis.mechanism_id not in known_mechanisms:
            raise ValueError(f"Unknown mechanism in hypothesis set: {hypothesis.mechanism_id}")
        if hypothesis.mechanism_id in seen_mechanisms:
            raise ValueError(f"Duplicate mechanism in hypothesis set: {hypothesis.mechanism_id}")
        seen_mechanisms.add(hypothesis.mechanism_id)
        unknown_variants = set(hypothesis.variant_ids) - case_variant_ids
        if unknown_variants:
            raise ValueError(
                f"Hypothesis {hypothesis.hypothesis_id} references variants outside the case: "
                f"{sorted(unknown_variants)}"
            )
        expected_targets = registry.mechanisms[hypothesis.mechanism_id].subtype_targets
        if hypothesis.subtype_targets != expected_targets:
            raise ValueError(
                f"Hypothesis {hypothesis.hypothesis_id} subtype_targets do not match the registry"
            )
        if allowed_evidence_refs is not None:
            cited = set(hypothesis.evidence_refs) | set(hypothesis.counterevidence_refs)
            unavailable = cited - allowed_evidence_refs
            if unavailable:
                raise ValueError(
                    f"Hypothesis {hypothesis.hypothesis_id} cites unavailable evidence: "
                    f"{sorted(unavailable)}"
                )
        overlap = set(hypothesis.evidence_refs) & set(hypothesis.counterevidence_refs)
        if overlap:
            raise ValueError(
                f"Hypothesis {hypothesis.hypothesis_id} cites the same resources as evidence and "
                f"counterevidence: {sorted(overlap)}"
            )
    return hypotheses


def _variant_position(variant: VariantContext) -> int | None:
    match = re.search(r"p\.[A-Za-z*]+(\d+)", variant.hgvs_p or "")
    return int(match.group(1)) if match else None


def infer_variant_domain(variant: VariantContext) -> str:
    """Map the case's HGVS protein coordinate to the task registry vocabulary."""

    position = _variant_position(variant)
    if position is None:
        return "unknown"
    raw = next((name for start, end, name in DOMAINS if start <= position <= end), "unknown")
    return _DOMAIN_ALIASES.get(raw, raw)


def infer_variant_class(variant: VariantContext) -> str:
    unrecognized: str | None = None
    if variant.variant_type:
        raw = variant.variant_type.casefold()
        if "missense" in raw or "错义" in raw:
            return "missense"
        if "nonsense" in raw or "stop" in raw or "无义" in raw or "终止" in raw:
            return "nonsense"
        if "splice" in raw or "剪接" in raw:
            return "splice"
        if (
            "frame" in raw
            or "indel" in raw
            or "del" in raw
            or "dup" in raw
            or "移码" in raw
            or "缺失" in raw
            or "重复" in raw
        ):
            return "frameshift_or_indel"
        unrecognized = raw
    protein = (variant.hgvs_p or "").casefold()
    if "fs" in protein or "del" in protein or "dup" in protein:
        return "frameshift_or_indel"
    if "*" in protein or "ter" in protein:
        return "nonsense"
    if re.search(r"p\.[a-z]{1,3}\d+[a-z]{1,3}$", protein):
        return "missense"
    return unrecognized or "coding_effect_unknown"


def _candidate_mechanisms(case: PatientCase, ratio: float | None) -> list[str]:
    """Conservative offline baseline; never uses outcome labels or cohort data."""

    positions = [_variant_position(item) for item in case.variants]
    domains = {infer_variant_domain(item) for item in case.variants}
    classes = {infer_variant_class(item) for item in case.variants}
    platelets = case.first_level.platelet_count
    low_platelets = bool(
        platelets.observed and platelets.value is not None and platelets.value < 150
    )
    qualitative = ratio is not None and ratio < 0.7
    severe_loss = any(item in {"nonsense", "frameshift_or_indel"} for item in classes)

    if "A1" in domains:
        if qualitative and low_platelets:
            return ["M6_2B_A1_GOF", "M7_2M_A1_DISORDER", "M8_2M_A1_HYPERSTABLE"]
        return ["M7_2M_A1_DISORDER", "M8_2M_A1_HYPERSTABLE", "M6_2B_A1_GOF"]
    if "A2" in domains:
        return ["M5_2A_ADAMTS13", "M4_2A_ASSEMBLY", "M10_2M2A_INTERFACE"]
    if "D3" in domains or any(position is not None and 760 <= position <= 1240 for position in positions):
        return ["M11_2N_FVIII", "M2_CLEARANCE", "M1_SECRETION"]
    if severe_loss:
        return ["M3_SEVERE_LOF", "M1_SECRETION", "M2_CLEARANCE"]
    return ["M1_SECRETION", "M2_CLEARANCE", "M3_SEVERE_LOF"]


def deterministic_hypothesis_set(
    *,
    case: PatientCase,
    ratio: float | None,
    registry: ProtocolRegistry,
    revision: str,
    previous: MechanismHypothesisSet | None = None,
    new_evidence_refs: Iterable[str] = (),
    mechanism_assessment: dict[str, Any] | None = None,
) -> MechanismHypothesisSet:
    """Build or revise a transparent non-LLM baseline hypothesis space."""

    evidence_refs = list(dict.fromkeys(str(item) for item in new_evidence_refs if item))
    if previous is None:
        mechanism_ids = _candidate_mechanisms(case, ratio) + ["M_UNKNOWN"]
        probabilities = [0.36, 0.26, 0.20, 0.18]
        variant_ids = [item.source_row_id for item in case.variants]
        hypotheses: list[MechanismHypothesis] = []
        for index, (mechanism_id, probability) in enumerate(
            zip(mechanism_ids, probabilities), start=1
        ):
            definition = registry.mechanisms[mechanism_id]
            unknown = mechanism_id == "M_UNKNOWN"
            causal_chain = list(definition.causal_chain)
            if len(causal_chain) < 2:
                causal_chain = causal_chain + [definition.experimental_endpoint]
            hypotheses.append(
                MechanismHypothesis(
                    hypothesis_id=f"H{index}",
                    mechanism_id=mechanism_id,
                    variant_ids=variant_ids,
                    rank=index,
                    role="unknown" if unknown else ("leading" if index == 1 else "competing"),
                    probability=probability,
                    rationale=(
                        "An open-set alternative is retained because the supplied phenotype and variant "
                        "cannot exhaust the VWF mechanism space."
                        if unknown
                        else "This registry mechanism is a provisional explanation of the supplied case-local "
                        "phenotype and variant context; it is not a diagnosis or an outcome label."
                    ),
                    causal_chain=causal_chain,
                    testable_predictions=[definition.experimental_endpoint],
                    falsifiers=[
                        "A matched functional or molecular assay contradicts the predicted causal-chain direction."
                    ],
                    evidence_refs=evidence_refs,
                    evidence_gaps=[definition.experimental_endpoint],
                    query_concepts=list(dict.fromkeys(causal_chain[-2:] + [definition.experimental_endpoint])),
                    subtype_targets=definition.subtype_targets,
                )
            )
    else:
        hypotheses = [item.model_copy(deep=True) for item in previous.hypotheses]
        assessment = mechanism_assessment or {}
        supported = set(assessment.get("supports") or [])
        contradicted = set(assessment.get("contradicts") or [])
        weights: dict[str, float] = {}
        for item in hypotheses:
            weight = item.probability
            if item.mechanism_id in supported:
                weight *= 1.75
                item.evidence_refs = list(
                    dict.fromkeys(item.evidence_refs + evidence_refs)
                )
            if item.mechanism_id in contradicted:
                weight *= 0.40
                item.counterevidence_refs = list(
                    dict.fromkeys(item.counterevidence_refs + evidence_refs)
                )
            weights[item.hypothesis_id] = max(weight, 0.01)
        total = sum(weights.values()) or 1.0
        for item in hypotheses:
            item.probability = weights[item.hypothesis_id] / total
        hypotheses.sort(key=lambda item: item.probability, reverse=True)
        for rank, item in enumerate(hypotheses, start=1):
            item.rank = rank
            item.role = (
                "unknown"
                if item.mechanism_id == "M_UNKNOWN"
                else "leading"
                if rank == 1
                else "competing"
            )

    payload = MechanismHypothesisSet(
        revision=revision,  # type: ignore[arg-type]
        hypotheses=hypotheses,
        clinical_summary=(
            "This is an explicitly provisional, case-local mechanism ranking generated without access "
            "to retrospective outcome labels or cohort-level classifier targets."
        ),
        uncertainty_statement=(
            "The alternatives remain open until case-specific retrieval and discriminating functional or "
            "protocol-conformant computational evidence support or falsify their predictions."
        ),
    )
    return validate_hypothesis_set(payload, case=case, registry=registry, revision=revision)


def find_hypothesis(
    hypotheses: MechanismHypothesisSet, hypothesis_id: str
) -> MechanismHypothesis:
    try:
        return next(item for item in hypotheses.hypotheses if item.hypothesis_id == hypothesis_id)
    except StopIteration as exc:
        raise ValueError(f"Unknown selected hypothesis_id: {hypothesis_id}") from exc


def task_variant_for_hypothesis(
    case: PatientCase, hypothesis: MechanismHypothesis
) -> VariantContext:
    candidates = [item for item in case.variants if item.source_row_id in hypothesis.variant_ids]
    if not candidates:
        raise ValueError("Selected hypothesis has no case-local variant")
    return candidates[0]


def eligible_protocols(
    *,
    registry: ProtocolRegistry,
    hypothesis: MechanismHypothesis,
    variant: VariantContext,
) -> list[str]:
    domain = infer_variant_domain(variant).casefold()
    variant_class = infer_variant_class(variant).casefold()
    definition = registry.mechanisms[hypothesis.mechanism_id]
    eligible: list[str] = []
    for protocol_id in definition.allowed_protocols:
        protocol = registry.protocols.get(protocol_id)
        if protocol is None or not protocol.submission_enabled or protocol.status != "active":
            continue
        if domain not in {item.casefold() for item in protocol.eligible_domains}:
            continue
        if variant_class not in {item.casefold() for item in protocol.eligible_variant_classes}:
            continue
        eligible.append(protocol_id)
    return eligible


def deterministic_compute_decision(
    *,
    case: PatientCase,
    hypotheses: MechanismHypothesisSet,
    registry: ProtocolRegistry,
    acquisition_complete: bool,
) -> MechanismComputeDecision:
    """Transparent VOI baseline used for offline runs and invalid LLM output."""

    if not acquisition_complete:
        return MechanismComputeDecision(
            action="skip",
            evidence_sufficiency="insufficient",
            expected_information_gain=0.0,
            missing_evidence=["complete low-cost evidence acquisition"],
            why_this_changes_decision=(
                "Computational escalation is deferred because required low-cost evidence acquisition did not complete."
            ),
        )
    for hypothesis in hypotheses.hypotheses:
        if hypothesis.mechanism_id == "M_UNKNOWN":
            continue
        variant = task_variant_for_hypothesis(case, hypothesis)
        protocols = eligible_protocols(
            registry=registry, hypothesis=hypothesis, variant=variant
        )
        if not protocols:
            continue
        information_gain = min(0.80, max(0.10, 1.0 - hypothesis.probability))
        if information_gain < registry.document.planning_policy.minimum_expected_information_gain:
            continue
        competitors = [
            item.hypothesis_id
            for item in hypotheses.hypotheses
            if item.hypothesis_id != hypothesis.hypothesis_id
        ]
        return MechanismComputeDecision(
            action="compute",
            selected_hypothesis_id=hypothesis.hypothesis_id,
            competing_hypothesis_ids=competitors,
            protocol_id=protocols[0],
            evidence_sufficiency="ambiguous",
            expected_information_gain=information_gain,
            missing_evidence=list(hypothesis.evidence_gaps),
            why_this_changes_decision=(
                "The locked protocol can discriminate the selected causal mechanism from retained competing "
                "mechanisms using matched controls and predefined measurements."
            ),
        )
    return MechanismComputeDecision(
        action="skip",
        evidence_sufficiency="insufficient",
        expected_information_gain=0.0,
        missing_evidence=[
            "No active registry protocol is eligible for the current variant and mechanism hypotheses."
        ],
        why_this_changes_decision=(
            "Launching an ineligible or weakly observable computation would not provide a valid discriminator."
        ),
    )


def validate_compute_decision(
    value: MechanismComputeDecision | dict[str, Any],
    *,
    case: PatientCase,
    hypotheses: MechanismHypothesisSet,
    registry: ProtocolRegistry,
    acquisition_complete: bool,
) -> MechanismComputeDecision:
    decision = MechanismComputeDecision.model_validate(value)
    if decision.action == "skip":
        return decision
    if not acquisition_complete:
        raise ValueError("compute is forbidden before low-cost evidence acquisition completes")
    assert decision.selected_hypothesis_id and decision.protocol_id
    selected = find_hypothesis(hypotheses, decision.selected_hypothesis_id)
    if selected.mechanism_id == "M_UNKNOWN":
        raise ValueError("M_UNKNOWN cannot be selected for a protocol task")
    available_ids = {item.hypothesis_id for item in hypotheses.hypotheses}
    if not set(decision.competing_hypothesis_ids).issubset(available_ids):
        raise ValueError("compute decision contains unknown competing hypothesis IDs")
    if not any(
        find_hypothesis(hypotheses, item).mechanism_id == "M_UNKNOWN"
        for item in decision.competing_hypothesis_ids
    ):
        raise ValueError("M_UNKNOWN must remain an explicit compute competitor")
    variant = task_variant_for_hypothesis(case, selected)
    allowed = eligible_protocols(registry=registry, hypothesis=selected, variant=variant)
    if decision.protocol_id not in allowed:
        raise ValueError("selected protocol is not eligible for the selected mechanism/variant")
    if (
        decision.expected_information_gain
        < registry.document.planning_policy.minimum_expected_information_gain
    ):
        raise ValueError("expected information gain is below the registry threshold")
    return decision


def _subtype_probabilities(
    hypotheses: MechanismHypothesisSet, registry: ProtocolRegistry
) -> dict[str, float]:
    probabilities: dict[str, float] = {}
    for hypothesis in hypotheses.hypotheses:
        targets = registry.mechanisms[hypothesis.mechanism_id].subtype_targets or ["unresolved"]
        share = hypothesis.probability / len(targets)
        for target in targets:
            probabilities[target] = probabilities.get(target, 0.0) + share
    total = sum(probabilities.values()) or 1.0
    normalized = {key: value / total for key, value in probabilities.items()}
    # Stable rounding while preserving a sum of exactly one for strict contracts.
    keys = list(normalized)
    if keys:
        rounded = {key: round(normalized[key], 8) for key in keys[:-1]}
        rounded[keys[-1]] = round(1.0 - sum(rounded.values()), 8)
        return rounded
    return {"unresolved": 1.0}


def decision_to_task_proposal(
    *,
    case: PatientCase,
    hypotheses: MechanismHypothesisSet,
    decision: MechanismComputeDecision,
    registry: ProtocolRegistry,
    current_evidence_refs: Iterable[str],
) -> TaskProposal:
    """Convert a validated VOI decision into the immutable handoff input."""

    decision = validate_compute_decision(
        decision,
        case=case,
        hypotheses=hypotheses,
        registry=registry,
        acquisition_complete=True,
    )
    if decision.action != "compute":
        raise ValueError("Only compute decisions can become TaskProposal")
    assert decision.selected_hypothesis_id and decision.protocol_id
    selected = find_hypothesis(hypotheses, decision.selected_hypothesis_id)
    variant = task_variant_for_hypothesis(case, selected)
    if not variant.hgvs_p:
        raise ValueError("Mechanism computation requires a protein HGVS change")
    competing_mechanisms = list(
        dict.fromkeys(
            find_hypothesis(hypotheses, item).mechanism_id
            for item in decision.competing_hypothesis_ids
        )
    )
    return TaskProposal(
        patient_id=case.patient_id,
        variant=VariantSpec(
            hgvs_c=variant.hgvs_c,
            hgvs_p=variant.hgvs_p,
            zygosity=variant.zygosity or "unknown",
            domain=infer_variant_domain(variant),
            variant_class=infer_variant_class(variant),
        ),
        mechanism_id=selected.mechanism_id,
        protocol_id=decision.protocol_id,
        hypothesis_rationale=selected.rationale,
        competing_hypotheses=competing_mechanisms,
        decision_context=DecisionContext(
            evidence_retrieval_complete=True,
            evidence_sufficiency=decision.evidence_sufficiency,
            candidate_hypotheses=list(
                dict.fromkeys(item.mechanism_id for item in hypotheses.hypotheses)
            ),
            current_subtype_probabilities=_subtype_probabilities(hypotheses, registry),
            current_evidence=list(dict.fromkeys(str(item) for item in current_evidence_refs if item)),
            missing_evidence=decision.missing_evidence,
            why_this_task_changes_decision=decision.why_this_changes_decision,
            expected_information_gain=decision.expected_information_gain,
        ),
    )


class JSONMechanismResultBank:
    """Read-only exact-signature emulator for Level-II acquisition-policy evals."""

    name = "json_mechanism_result_bank"
    version = "v1"

    def __init__(
        self,
        path: str | Path,
        *,
        registry: ProtocolRegistry,
        artifact_root: str | Path | None = None,
    ):
        source = Path(path)
        if source.is_dir():
            jsonl = source / "result_bank.jsonl"
            json_file = source / "result_bank.json"
            source = jsonl if jsonl.is_file() else json_file
        if not source.is_file():
            raise FileNotFoundError(f"Mechanism result bank not found: {source}")
        if source.suffix == ".jsonl":
            raw_records = [
                json.loads(line)
                for line in source.read_text(encoding="utf-8").splitlines()
                if line.strip()
            ]
        else:
            payload = json.loads(source.read_text(encoding="utf-8"))
            raw_records = payload.get("records", []) if isinstance(payload, dict) else payload
        self.source = source
        self.registry = registry
        self.artifact_root = Path(artifact_root).resolve() if artifact_root is not None else None
        self.records = [MechanismReplayRecord.model_validate(item) for item in raw_records]
        record_ids = [item.record_id for item in self.records]
        if len(record_ids) != len(set(record_ids)):
            raise ValueError("Mechanism result bank contains duplicate record_id values")
        for record in self.records:
            request = MechanismTaskRequest.model_validate(record.request)
            result = MechanismTaskResult.model_validate(record.result)
            validate_task_request(request, self.registry)
            validate_task_result(
                result,
                request,
                self.registry,
                artifact_root=self.artifact_root,
            )
            expected = compute_signature_for_request(request)
            if record.compute_signature != expected:
                raise ValueError(
                    f"Replay record {record.record_id} compute_signature does not match its request"
                )

    def lookup(self, proposal: TaskProposal | dict[str, Any]) -> MechanismReplayRecord | None:
        proposal = TaskProposal.model_validate(proposal)
        prospective = create_task_request(
            proposal,
            self.registry,
            source_commit="0" * 40,
            task_id="mtask-" + "0" * 32,
        )
        signature = compute_signature_for_request(prospective)
        matches = [
            item
            for item in self.records
            if item.compute_signature == signature
        ]
        if len(matches) > 1:
            raise ValueError(
                "Mechanism result bank has an ambiguous exact signature for "
                f"{proposal.variant.hgvs_p}/{proposal.protocol_id}/{proposal.mechanism_id}"
            )
        if not matches:
            return None
        return matches[0]


def assessment_from_replay(record: MechanismReplayRecord | None) -> dict[str, list[str]]:
    if record is None:
        return {"supports": [], "contradicts": [], "indeterminate": []}
    result = MechanismTaskResult.model_validate(record.result)
    assessment = result.mechanism_assessment.model_dump(mode="json")
    return {
        "supports": list(assessment.get("supports") or []),
        "contradicts": list(assessment.get("contradicts") or []),
        "indeterminate": list(assessment.get("indeterminate") or []),
    }


def compute_signature_for_request(
    request: MechanismTaskRequest | dict[str, Any],
) -> str:
    """Hash only fields that define the scientific computation and its subject.

    Task IDs, authoring times, source commits, clinical posterior text and request
    digests are intentionally excluded.  Protocol/registry digests, controls,
    measurements, variant identity, execution tier and the competing mechanism
    space remain locked, so a replay cannot cross a scientific configuration.
    """

    request = MechanismTaskRequest.model_validate(request)
    return content_digest(
        {
            "patient_id": request.patient_id,
            "variant": request.variant.model_dump(mode="json"),
            "hypothesis": {
                "mechanism_id": request.hypothesis.mechanism_id,
                "competing_hypotheses": sorted(request.hypothesis.competing_hypotheses),
            },
            "acquisition": request.acquisition.model_dump(mode="json"),
            "execution": {
                "tier": request.execution.tier,
                "resource_budget": request.execution.resource_budget,
            },
        }
    )


def replay_bundle(
    record: MechanismReplayRecord,
    *,
    registry: ProtocolRegistry,
    artifact_root: str | Path | None = None,
) -> FHIRBundle:
    request = MechanismTaskRequest.model_validate(record.request)
    result = MechanismTaskResult.model_validate(record.result)
    bundle = result_to_fhir_bundle(
        result,
        request,
        registry,
        artifact_root=artifact_root,
    )
    return FHIRBundle.model_validate(bundle)
