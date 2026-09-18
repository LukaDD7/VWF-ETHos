from __future__ import annotations

from datetime import datetime, timezone
from enum import Enum
from typing import Annotated, Any, Literal, Optional, TypedDict
import operator

from pydantic import BaseModel, ConfigDict, Field, StrictBool, model_validator


ActionCode = Literal[
    "COMPLETE_FIRST_LEVEL",
    "RIPA",
    "VWF_MULTIMER",
    "VWF_CB",
    "VWF_FVIIIB",
    "VWF_PP",
    "DDAVP_0_1_4H",
    "WAIT_SECOND_LEVEL_RESULTS",
    "WAIT_GENETICS",
    "EXPERT_REVIEW",
]

# Doctor-facing reports are produced from the complete case-local evidence
# snapshot supplied to a run. Missing tests may be recommended, but the
# workflow must not emit a synthetic "wait" state for unavailable results.
ReportActionCode = Literal[
    "COMPLETE_FIRST_LEVEL",
    "RIPA",
    "VWF_MULTIMER",
    "VWF_CB",
    "VWF_FVIIIB",
    "VWF_PP",
    "DDAVP_0_1_4H",
    "EXPERT_REVIEW",
]


class MissingReason(str, Enum):
    NOT_RECORDED = "not_recorded"
    NOT_AVAILABLE = "not_available"
    NOT_DONE = "not_done"
    PENDING = "pending"


class ObservedValue(BaseModel):
    value: Optional[float] = None
    raw: str = ""
    observed: bool = False
    unit: Optional[str] = None
    reference_range: Optional[str] = None
    method: Optional[str] = None
    reagent_concentration_mg_ml: Optional[float] = None
    source_number_format: Optional[str] = None
    normalization_note: Optional[str] = None
    missing_reason: Optional[MissingReason] = None


class FirstLevelLabs(BaseModel):
    vwf_ag: ObservedValue
    vwf_act: ObservedValue
    fviii_c: ObservedValue
    platelet_count: ObservedValue


class DDAVPSeries(BaseModel):
    vwf_ag_pre: ObservedValue = Field(default_factory=ObservedValue)
    vwf_ag_0_5h: ObservedValue = Field(default_factory=ObservedValue)
    vwf_ag_1h: ObservedValue = Field(default_factory=ObservedValue)
    vwf_ag_4h: ObservedValue = Field(default_factory=ObservedValue)
    vwf_act_pre: ObservedValue = Field(default_factory=ObservedValue)
    vwf_act_0_5h: ObservedValue = Field(default_factory=ObservedValue)
    vwf_act_1h: ObservedValue = Field(default_factory=ObservedValue)
    vwf_act_4h: ObservedValue = Field(default_factory=ObservedValue)
    fviii_c_pre: ObservedValue = Field(default_factory=ObservedValue)
    fviii_c_0_5h: ObservedValue = Field(default_factory=ObservedValue)
    fviii_c_1h: ObservedValue = Field(default_factory=ObservedValue)
    fviii_c_4h: ObservedValue = Field(default_factory=ObservedValue)
    reported_response: Optional[str] = None


class ClinicalContext(BaseModel):
    sex: Optional[str] = None
    age_text: Optional[str] = None
    disease_course: Optional[str] = None
    symptoms: Optional[str] = None
    family_history: Optional[str] = None
    isth_bat: ObservedValue = Field(default_factory=ObservedValue)
    high_dose_ristocetin: ObservedValue = Field(default_factory=ObservedValue)
    low_dose_ristocetin: ObservedValue = Field(default_factory=ObservedValue)
    ddavp: DDAVPSeries = Field(default_factory=DDAVPSeries)
    prior_treatment: Optional[str] = None
    comorbidity: Optional[str] = None
    parental_phenotype: Optional[str] = None
    # Evaluation-author supplied interpretation hints are never serialized to an
    # agent. They are retained only for backwards-compatible workbook parsing.
    interpretation_constraints: list[str] = Field(default_factory=list, exclude=True, repr=False)


class VariantContext(BaseModel):
    source_row_id: str
    # Private lookup key for joining local computational artifacts. It is
    # deliberately excluded from prompts, FHIR, traces, and reports.
    source_lookup_id: Optional[str] = Field(default=None, exclude=True, repr=False)
    variant_index: int
    hgvs_c: Optional[str] = None
    hgvs_p: Optional[str] = None
    chromosomal_position: Optional[str] = None
    gene: str = "VWF"
    variant_type: Optional[str] = None
    zygosity: Optional[str] = None
    reported_phase: Optional[str] = None
    reported_acmg: Optional[str] = Field(default=None, exclude=True, repr=False)
    genome_build: Optional[str] = None
    hg38_chromosome: Optional[str] = None
    hg38_position: Optional[int] = None
    hg38_ref: Optional[str] = None
    hg38_alt: Optional[str] = None
    alphagenome_request_status: Optional[str] = None
    boltz_request_status: Optional[str] = None
    benign_reported: bool = Field(default=False, exclude=True, repr=False)
    phase_status: Literal["single", "unknown", "not_applicable"] = "single"


class PatientCase(BaseModel):
    patient_id: str
    source_lookup_id: Optional[str] = Field(default=None, exclude=True, repr=False)
    episode_id: str
    source_row_ids: list[str]
    first_level: FirstLevelLabs
    variants: list[VariantContext]
    clinical_context: ClinicalContext = Field(default_factory=ClinicalContext)


class ClinicalAction(BaseModel):
    action_code: ActionCode
    rank: int
    status: Literal["recommended", "not_available", "deferred", "not_applicable"]
    availability: Literal["unknown", "available", "not_available"]
    clinical_hypothesis: list[str]
    expected_discriminator: str
    rationale: str
    requires_human_confirmation: bool = True
    provenance: list[str]


class EvidenceItem(BaseModel):
    source: str
    source_record_id: str
    query: str
    retrieved_at: str
    source_version: str
    supports: list[str] = Field(default_factory=list)
    refutes: list[str] = Field(default_factory=list)
    conclusion: str
    confidence: Optional[float] = None
    evidence_level: Literal["research_input", "clinical_database", "guideline", "mechanism_model"] = "research_input"
    provenance_url: Optional[str] = None
    citation: Optional[str] = None
    raw_payload_hash: Optional[str] = None
    limitations: list[str] = Field(default_factory=list)
    raw_excerpt_locator: Optional[str] = None
    # Machine-readable, case-local computational measurements.  This payload is
    # deliberately limited to the queried variant and its matched reference;
    # cohort labels, batch ranges, and retrospective percentiles are forbidden.
    computational_payload: dict[str, Any] = Field(default_factory=dict)


class SafetyFlag(BaseModel):
    code: str
    severity: Literal["info", "warning", "critical"]
    message: str
    requires_expert_review: bool = True


class MechanismHypothesis(BaseModel):
    """One falsifiable, case-local mechanism hypothesis.

    This object intentionally separates a molecular mechanism from a final
    clinical label.  It is produced before evidence acquisition and revised as
    evidence arrives, which makes hypothesis quality and update behaviour
    independently evaluable.
    """

    model_config = ConfigDict(extra="forbid")

    hypothesis_id: str = Field(pattern=r"^H[1-9][0-9]*$")
    mechanism_id: str
    variant_ids: list[str] = Field(min_length=1)
    rank: int = Field(ge=1)
    role: Literal["leading", "competing", "unknown"]
    probability: float = Field(ge=0, le=1)
    rationale: str = Field(min_length=20)
    causal_chain: list[str] = Field(min_length=2)
    testable_predictions: list[str] = Field(min_length=1)
    falsifiers: list[str] = Field(min_length=1)
    evidence_refs: list[str] = Field(default_factory=list)
    counterevidence_refs: list[str] = Field(default_factory=list)
    evidence_gaps: list[str] = Field(min_length=1)
    query_concepts: list[str] = Field(min_length=1)
    subtype_targets: list[str] = Field(default_factory=list)


class MechanismHypothesisSet(BaseModel):
    """Auditable competing-hypothesis state at one workflow revision."""

    model_config = ConfigDict(extra="forbid")

    schema_version: Literal["vwd-mechanism-hypotheses-v1"] = "vwd-mechanism-hypotheses-v1"
    revision: Literal["initial", "post_acquisition", "post_compute"]
    registry_digest: Optional[str] = None
    evidence_snapshot_digest: Optional[str] = None
    parent_revision_digest: Optional[str] = None
    hypotheses: list[MechanismHypothesis] = Field(min_length=3)
    clinical_summary: str = Field(min_length=20)
    uncertainty_statement: str = Field(min_length=20)

    @model_validator(mode="after")
    def validate_competing_space(self) -> "MechanismHypothesisSet":
        identifiers = [item.hypothesis_id for item in self.hypotheses]
        ranks = [item.rank for item in self.hypotheses]
        if len(identifiers) != len(set(identifiers)):
            raise ValueError("hypothesis_id values must be unique")
        if len(ranks) != len(set(ranks)):
            raise ValueError("hypothesis ranks must be unique")
        if sorted(ranks) != list(range(1, len(ranks) + 1)):
            raise ValueError("hypothesis ranks must be contiguous starting at 1")
        ranked = sorted(self.hypotheses, key=lambda item: item.rank)
        if any(
            later.probability > earlier.probability + 1e-9
            for earlier, later in zip(ranked, ranked[1:])
        ):
            raise ValueError("hypothesis ranks must be non-increasing by probability")
        leaders = [item for item in self.hypotheses if item.role == "leading"]
        if len(leaders) != 1 or leaders[0].rank != 1:
            raise ValueError("exactly one rank-1 leading hypothesis is required")
        unknown = [item for item in self.hypotheses if item.mechanism_id == "M_UNKNOWN"]
        if len(unknown) != 1 or unknown[0].role != "unknown":
            raise ValueError("exactly one M_UNKNOWN hypothesis with role=unknown is required")
        if unknown[0].probability <= 0:
            raise ValueError("M_UNKNOWN must retain non-zero probability")
        if any(item.role == "unknown" and item.mechanism_id != "M_UNKNOWN" for item in self.hypotheses):
            raise ValueError("only M_UNKNOWN may use role=unknown")
        if len([item for item in self.hypotheses if item.mechanism_id != "M_UNKNOWN"]) < 2:
            raise ValueError("a leading mechanism and at least one known competing mechanism are required")
        total = sum(item.probability for item in self.hypotheses)
        if abs(total - 1.0) > 0.02:
            raise ValueError(f"mechanism probabilities must sum to 1 (received {total:.4f})")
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
        serialized = self.model_dump_json().casefold()
        leaked = [token for token in forbidden if token in serialized]
        if leaked:
            raise ValueError(f"mechanism hypotheses contain masked evaluation labels: {leaked}")
        return self


class MechanismComputeDecision(BaseModel):
    """Scientific value-of-information decision, independent of backend route."""

    model_config = ConfigDict(extra="forbid")

    action: Literal["skip", "compute"]
    selected_hypothesis_id: Optional[str] = None
    competing_hypothesis_ids: list[str] = Field(default_factory=list)
    protocol_id: Optional[str] = None
    evidence_sufficiency: Literal["insufficient", "ambiguous", "adequate"]
    expected_information_gain: float = Field(ge=0, le=1)
    missing_evidence: list[str] = Field(default_factory=list)
    why_this_changes_decision: str = Field(min_length=20)

    @model_validator(mode="after")
    def validate_compute_fields(self) -> "MechanismComputeDecision":
        if self.action == "compute":
            if not self.selected_hypothesis_id or not self.protocol_id:
                raise ValueError("compute requires selected_hypothesis_id and protocol_id")
            if not self.competing_hypothesis_ids:
                raise ValueError("compute requires at least one competing hypothesis")
            if len(self.competing_hypothesis_ids) != len(set(self.competing_hypothesis_ids)):
                raise ValueError("competing_hypothesis_ids must be unique")
            if self.selected_hypothesis_id in self.competing_hypothesis_ids:
                raise ValueError("selected hypothesis cannot compete with itself")
            if self.evidence_sufficiency == "adequate":
                raise ValueError("compute is not allowed when current evidence is adequate")
            if not self.missing_evidence:
                raise ValueError("compute requires an explicit missing-evidence discriminator")
        elif any(
            (
                self.selected_hypothesis_id is not None,
                bool(self.competing_hypothesis_ids),
                self.protocol_id is not None,
            )
        ):
            raise ValueError("skip must not lock a hypothesis or computational protocol")
        return self


class MechanismReplayRecord(BaseModel):
    """Strict record accepted by the offline mechanism result-bank emulator."""

    model_config = ConfigDict(extra="forbid")

    record_id: str
    compute_signature: str = Field(pattern=r"^sha256:[0-9a-f]{64}$")
    request: dict[str, Any]
    result: dict[str, Any]
    provenance: dict[str, Any] = Field(default_factory=dict)


class FinalClinicalPackage(BaseModel):
    patient_id: str
    candidate_subtypes: list[str]
    confidence: Literal["low", "moderate", "high"]
    opinion: str
    abstention: bool
    expert_review_required: bool
    recommended_actions: list[ClinicalAction]
    subtype_tendencies: list["SubtypeTendency"]
    subtype_assessments: list["SubtypeAssessment"] = Field(default_factory=list)
    computational_assessments: list["ComputationalMechanismAssessment"] = Field(default_factory=list)
    modality_assessments: list["AlphaGenomeModalityAssessment"] = Field(default_factory=list)
    md_layer_assessments: list["MDLayerAssessment"] = Field(default_factory=list)
    supporting_evidence: list[str]
    contradicting_evidence: list[str]
    missing_information: list[str]
    limitations: list[str]
    provenance: list[str]
    mechanism_hypotheses_initial: Optional[MechanismHypothesisSet] = None
    mechanism_hypotheses_final: Optional[MechanismHypothesisSet] = None
    mechanism_compute_decision: Optional[MechanismComputeDecision] = None


class EvidenceConflict(BaseModel):
    conflict_id: str
    conflict_type: Literal[
        "classification_vs_population_frequency",
        "classification_vs_prediction",
        "database_vs_database",
        "missing_discriminator",
        "insufficient_evidence",
    ]
    severity: Literal["info", "warning", "critical"]
    evidence_refs: list[str]
    description: str
    explanation: str
    recommended_action: Literal["expert_review", "additional_evidence", "accept_uncertainty"]


class SubtypeTendency(BaseModel):
    subtype_label: str
    score: float
    confidence: Literal["low", "moderate"]
    rationale: str
    evidence_refs: list[str]


class AcquisitionDecision(BaseModel):
    """One auditable action selected by the acquisition agent."""

    model_config = ConfigDict(extra="forbid")

    action: Literal["call_tool", "finish"]
    tool: Optional[str] = None
    operation: Optional[str] = None
    arguments: dict[str, Any] = Field(default_factory=dict)
    rationale: str
    hypothesis_ids: list[str] = Field(default_factory=list)
    evidence_goal: Literal["baseline", "support", "challenge", "discriminate"] = "baseline"
    expected_discriminator: Optional[str] = None

    @model_validator(mode="after")
    def validate_action_fields(self) -> "AcquisitionDecision":
        if self.action == "call_tool" and (not self.tool or not self.operation):
            raise ValueError("call_tool requires tool and operation")
        if self.action == "finish" and (self.tool or self.operation):
            raise ValueError("finish must not specify tool or operation")
        if self.action == "call_tool" and self.evidence_goal != "baseline":
            if not self.hypothesis_ids:
                raise ValueError("hypothesis-directed tool calls require hypothesis_ids")
            if not (self.expected_discriminator or "").strip():
                raise ValueError("hypothesis-directed tool calls require expected_discriminator")
        return self


class SubtypeAssessment(BaseModel):
    model_config = ConfigDict(extra="forbid")

    subtype: str
    confidence: Literal["low", "moderate", "high"]
    interpretation: str
    evidence_refs: list[str] = Field(default_factory=list)
    counterevidence_refs: list[str] = Field(default_factory=list)


class ComputationalMechanismAssessment(BaseModel):
    """Required interpretation of one supplied AlphaGenome/Boltz/MD result."""

    model_config = ConfigDict(extra="forbid")

    source_name: str
    evidence_ref: str
    signal_assessment: Literal["supports", "contradicts", "context_only", "no_material_signal"]
    observed_result: str
    reference_comparison: str
    mechanism_interpretation: str
    affected_mechanisms: list[str] = Field(default_factory=list)
    alternative_explanations: list[str] = Field(default_factory=list)
    confidence: Literal["low", "moderate", "high"]


class AlphaGenomeModalityAssessment(BaseModel):
    """Auditable selection of the AlphaGenome measurement actually interpreted."""

    model_config = ConfigDict(extra="forbid")

    evidence_ref: str
    modality: str
    status: Literal["available", "unavailable", "not_returned", "failed_qc"] = "available"
    measurement_codes: list[str] = Field(default_factory=list)
    comparison_scope: Literal[
        "gene_mask_scorer", "paired_raw_track", "whole_interval_summary", "mixed", "unavailable"
    ] = "gene_mask_scorer"
    paired_measurement_disposition: Literal[
        "selected", "not_selected_scope_not_relevant", "not_available"
    ] = "not_available"
    track_or_biosample: list[str] = Field(default_factory=list)
    units: Optional[str] = None
    ref_value: Any = None
    alt_value: Any = None
    delta_value: Any = None
    observed_comparison: str
    interpretation: str
    role: str
    limitations: list[str] = Field(default_factory=list)

    @model_validator(mode="before")
    @classmethod
    def migrate_legacy_measurement_code(cls, value: Any) -> Any:
        """Read archived runs while writing only the plural, auditable field."""

        if isinstance(value, dict) and "measurement_codes" not in value:
            legacy = value.get("measurement_code")
            if legacy:
                value = {key: item for key, item in value.items() if key != "measurement_code"}
                value["measurement_codes"] = [str(legacy)]
                if "comparison_scope" not in value:
                    if str(legacy).startswith("alphagenome.paired_"):
                        value["comparison_scope"] = "paired_raw_track"
                        value["paired_measurement_disposition"] = "selected"
                    elif str(legacy).startswith("alphagenome.raw_"):
                        value["comparison_scope"] = "whole_interval_summary"
        return value


class MDLayerAssessment(BaseModel):
    """One explicit MD layer, including the actual comparator and physical meaning."""

    model_config = ConfigDict(extra="forbid")

    evidence_ref: str
    measurement_code: str
    status: str = "available"
    comparison_kind: Literal["case_vs_matched_wt", "within_case_only", "unavailable"]
    case_value: Any = None
    reference_value: Any = None
    observed_difference: Any = None
    physical_meaning: str
    mechanism_interpretation: str
    mechanism_contribution: Literal["supports", "contradicts", "context_only", "no_material_signal", "unavailable"]
    alternative_explanations: list[str] = Field(default_factory=list)
    bridge_evidence_refs: list[str] = Field(default_factory=list)
    confidence: Literal["low", "moderate", "high"]


class EvidenceGapDecision(BaseModel):
    """Bounded pre-report decision; it may request one missing literature bridge."""

    model_config = ConfigDict(extra="forbid")

    action: Literal["ready", "search_pubmed"]
    query: Optional[str] = None
    target_evidence_ref: Optional[str] = None
    target_measurement_codes: list[str] = Field(default_factory=list)
    full_text_terms: list[str] = Field(default_factory=list)
    rationale: str

    @model_validator(mode="after")
    def validate_query(self) -> "EvidenceGapDecision":
        if self.action == "search_pubmed" and not (self.query or "").strip():
            raise ValueError("search_pubmed requires a non-empty query")
        if self.action == "search_pubmed" and not self.target_measurement_codes:
            raise ValueError("search_pubmed requires at least one target measurement code")
        if self.action == "search_pubmed" and not (self.target_evidence_ref or "").strip():
            raise ValueError("search_pubmed requires target_evidence_ref")
        if self.action == "ready" and self.query:
            raise ValueError("ready must not include a query")
        return self


class RecommendedNextStep(BaseModel):
    model_config = ConfigDict(extra="forbid")

    action_code: ReportActionCode
    priority: int = Field(ge=1, le=10)
    rationale: str
    evidence_refs: list[str] = Field(default_factory=list)


class MechanismReasoningOutput(BaseModel):
    """Strict contract returned by the final reasoning agent."""

    model_config = ConfigDict(extra="forbid")

    report_markdown: str
    subtype_assessments: list[SubtypeAssessment]
    computational_assessments: list[ComputationalMechanismAssessment]
    overall_confidence: Literal["low", "moderate", "high"]
    abstention: StrictBool
    expert_review_required: StrictBool
    supporting_evidence_refs: list[str]
    contradicting_evidence_refs: list[str]
    missing_information: list[str]
    recommended_next_steps: list[RecommendedNextStep]
    evidence_checks: list[dict[str, Any]] = Field(default_factory=list)
    modality_assessments: list[AlphaGenomeModalityAssessment] = Field(default_factory=list)
    md_layer_assessments: list[MDLayerAssessment] = Field(default_factory=list)


FinalClinicalPackage.model_rebuild()


class TraceEvent(BaseModel):
    run_id: str
    case_id: str
    node: str
    timestamp: str
    detail: dict[str, Any] = Field(default_factory=dict)


class VWDWorkflowState(TypedDict, total=False):
    run_id: str
    case: PatientCase
    mode: Literal["retrospective", "interactive"]
    decision_time: Optional[str]
    first_level: FirstLevelLabs
    variants: list[VariantContext]
    vwf_act_ag_ratio: Optional[float]
    missing_critical_fields: list[str]
    pre_genetic_hypotheses: list[str]
    mechanism_hypotheses_initial: MechanismHypothesisSet
    mechanism_hypotheses_post_acquisition: MechanismHypothesisSet
    mechanism_hypotheses_post_compute: MechanismHypothesisSet
    mechanism_hypotheses: MechanismHypothesisSet
    mechanism_hypothesis_audit: Annotated[list[dict[str, Any]], operator.add]
    mechanism_compute_decision: MechanismComputeDecision
    mechanism_compute_route: Literal["skip", "replay", "async"]
    mechanism_task_proposal: dict[str, Any]
    mechanism_compute_status: Literal[
        "not_requested",
        "deferred",
        "replay_miss",
        "replayed",
        "proposed",
        "awaiting_compute",
        "ingested",
        "failed",
    ]
    mechanism_compute_audit: Annotated[list[dict[str, Any]], operator.add]
    mechanism_result: dict[str, Any]
    mechanism_fhir_bundle: Any | None
    # Shared keys used when the checkpointed async mechanism subgraph is
    # composed into this parent graph.
    proposal: dict[str, Any]
    source_commit: str
    task_id: str
    request: dict[str, Any]
    request_digest: str
    task_branch: Optional[str]
    result_status: Literal["completed", "failed", "inconclusive"]
    result: dict[str, Any]
    fhir_bundle: Any | None
    events: list[dict[str, Any]]
    pre_genetic_route: Literal["second_level", "wait_genetics"]
    recommended_actions: list[ClinicalAction]
    second_level_environment: Literal["provided", "auto_unavailable"]
    second_level_status: Literal["not_observed", "waiting", "observed", "not_available"]
    evidence_plan: list[dict[str, Any]]
    evidence_items: list[EvidenceItem]
    provider_calls: Annotated[list[dict[str, Any]], operator.add]
    second_level_bundle: Any | None
    fhir_evidence_bundle: Any | None
    evidence_conflicts: list[EvidenceConflict]
    evidence_missing: list[str]
    evidence_conflict_summary: str
    acmg_evidence_hints: list[str]
    subtype_tendencies: list[SubtypeTendency]
    subtype_assessments: list[SubtypeAssessment]
    candidate_subtypes: list[str]
    safety_flags: list[SafetyFlag]
    llm_summary: Optional[str]
    llm_provider: Optional[str]
    input_preparation_audit: dict[str, Any]
    acquisition_agent_log: list[dict[str, Any]]
    acquisition_complete: bool
    agent_visible_evidence_refs: list[str]
    reasoning_agent_audit: dict[str, Any]
    final_opinion: Optional[FinalClinicalPackage]
    status: Literal[
        "running",
        "waiting_second_level",
        "waiting_genetics",
        "expert_review",
        "completed",
        "failed",
    ]
    trace: Annotated[list[TraceEvent], operator.add]


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()
