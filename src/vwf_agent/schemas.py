"""Strict Pydantic v2 Wire schemas for VWF/VWD Variant & Subtyping Agent.

Inspired by PDAC v3.0 (`ConfigDict(extra="forbid")`, zero improvisation):
- Explicit typed distinction between OBSERVED, BELOW_LOD, ZERO, NOT_DETECTED,
  NOT_TESTED, NOT_REPORTED, and MISSING.
- Strict separation between 06A (allele-level pathogenicity reassessment) and
  06B (case-level VWD subtyping).
- Strict separation between REASSESSMENT_PENDING and RETAINED_VUS.
- Strict separation between agent candidate outputs and expert sign-off.
"""

from __future__ import annotations

import os
import re
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator


class Wire(BaseModel):
    """Base contract model forbidding undeclared fields."""

    model_config = ConfigDict(extra="forbid", validate_assignment=True)


# ---------------------------------------------------------------------------
# Core Enums & Literals
# ---------------------------------------------------------------------------

ValueStatus = Literal[
    "OBSERVED",
    "BELOW_LOD",
    "ZERO",
    "NOT_DETECTED",
    "NOT_TESTED",
    "NOT_REPORTED",
    "MISSING",
]

EvidenceGranularity = Literal[
    "CASE_LEVEL",
    "FAMILY_LEVEL",
    "VARIANT_SUMMARY",
    "COHORT_SUMMARY",
]

InheritanceMode = Literal[
    "AD",
    "AR",
    "AD_OR_AR",
    "UNSPECIFIED",
]

DiseaseSubtypeScope = Literal[
    "VWD_1",
    "VWD_1C",
    "VWD_2A",
    "VWD_2B",
    "VWD_2M",
    "VWD_2N",
    "VWD_3",
    "VWD_UNSPECIFIED",
]

RuleSetId = Literal[
    "CLINGEN_VWD_GN081_V1_0",  # 2A, 2B, 2M (AD) - Released v1.0
    "CLINGEN_VWD_GN090_V1_0",  # 2N (AR) - Released v1.0
    "ACMG_AMP_2015_GENERIC",   # Type 1 / Type 3 / unspecified (candidate only)
]

PathogenicityClass = Literal["P", "LP", "VUS", "LB", "B"]

ReassessmentStatus = Literal[
    "CANDIDATE_READY",
    "NEEDS_HUMAN_REVIEW",
    "REASSESSMENT_PENDING",
    "RETAINED_VUS",
    "EXPERT_SIGNED_OFF",
]

EvidenceDirection = Literal["PATHOGENIC", "BENIGN", "STANDALONE_BENIGN"]

EvidenceStrength = Literal[
    "VERY_STRONG",
    "STRONG",
    "MODERATE",
    "SUPPORTING",
    "STANDALONE",
]

EvidenceCategory = Literal[
    "POPULATION",
    "COMPUTATIONAL",
    "FUNCTIONAL",
    "CASE_SEGREGATION",
    "DE_NOVO",
    "ALLELIC_PHASE",
    "DOMAIN_HOTSPOT",
    "NULL_VARIANT",
    "DATABASE_LABEL",  # Retrieval/reference clue only; NEVER scores points
    "OTHER",
]

Zygosity = Literal[
    "HET",
    "HOM",
    "COMPOUND_HET",
    "HEMIZYGOUS",
    "SINGLE_VARIANT_ONLY",
    "NO_VARIANT_DETECTED",
    "UNKNOWN",
]

PhaseStatus = Literal["CIS", "TRANS", "UNCONFIRMED", "NOT_APPLICABLE"]

SubtypeLabel = Literal[
    "TYPE_1",
    "TYPE_1C",
    "TYPE_2A",
    "TYPE_2B",
    "TYPE_2M",
    "TYPE_2N",
    "TYPE_3",
    "SUSPECTED_1C",
    "SUSPECTED_2A_OR_2B",
    "SUSPECTED_2B",
    "SUSPECTED_2M",
    "SUSPECTED_2N",
    "UNCLASSIFIED",
    "NEEDS_REVIEW",
]

SubtypeConfidence = Literal[
    "CONFIRMED_CANDIDATE",
    "SUSPECTED",
    "UNCLASSIFIED",
    "NEEDS_REVIEW",
]

ReviewDisposition = Literal[
    "APPROVED",
    "APPROVED_WITH_MODIFICATIONS",
    "INSUFFICIENT_EVIDENCE",
    "ESCALATED_TO_ARBITRATION",
    "PENDING",
]

ReviewRecordType = Literal["HUMAN_REVIEW", "SYNTHETIC_TEST_ONLY"]

CallOutcomeStatus = Literal[
    "COMPLETE",
    "DRY_RUN",
    "SKIPPED_NO_INPUT",
    "QUOTA_BLOCKED",
    "TECHNICAL_UNSCORED",
    "SCHEMA_REJECTED",
]


# ---------------------------------------------------------------------------
# Stage 1: Variant Normalization & Annotation
# ---------------------------------------------------------------------------

class PopulationFrequency(Wire):
    source: str = "gnomAD_v4"
    version: str = "v4.1"
    dataset: Literal["exome", "genome", "joint", "unknown"] = "joint"
    qc_pass: bool | None = None
    ac: int | None = None
    an: int | None = None
    af: float | None = None
    grpmax_af: float | None = None
    hom_count: int | None = None
    mean_coverage: float | None = None
    coverage_adequate: bool | None = None
    an_adequate: bool | None = None
    status: ValueStatus = "MISSING"
    descriptive_af_lt_001: bool | None = None


class NormalizedAllele(Wire):
    """Canonical GRCh38 + MANE NM_000552.5 allele representation."""

    allele_key: str  # e.g. "chr12:6023828:G:A" or "NM_000552.5:c.3797C>T"
    raw_hgvs_c: str | None = None
    raw_hgvs_p: str | None = None
    canonical_transcript: str = "NM_000552.5"
    canonical_ensembl_transcript: str = "ENST00000261405.10"
    canonical_hgvs_c: str | None = None
    canonical_hgvs_p: str | None = None
    legacy_mature_protein: str | None = None
    legacy_offset_verified: bool = False
    grch38_chrom: str | None = "12"
    grch38_pos: int | None = None
    grch38_ref: str | None = None
    grch38_alt: str | None = None
    rsid: str | None = None
    exon: int | None = None
    domain_hint: str | None = None
    in_vwfp1_homologous_region: bool = False
    normalization_warnings: list[str] = Field(default_factory=list)
    requires_manual_mapping_review: bool = False

    # Baseline database snapshots (reference/retrieval clues only, never ACMG points)
    clinvar_vcv: str | None = None
    clinvar_classification: str | None = None
    clinvar_review_status: str | None = None
    clinvar_conditions: str | None = None
    hgmd_tag: str | None = None
    hgmd_disease: str | None = None
    hgmd_publications: list[str] = Field(default_factory=list)
    population_freq: PopulationFrequency = Field(default_factory=PopulationFrequency)

    @field_validator("allele_key")
    @classmethod
    def _non_empty_key(cls, value: str) -> str:
        if not value or not value.strip():
            raise ValueError("VWF_EMPTY_ALLELE_KEY")
        return value.strip()

    @model_validator(mode="after")
    def _enforce_vwfp1_flag(self) -> "NormalizedAllele":
        if self.exon is not None and 23 <= self.exon <= 34:
            if not self.in_vwfp1_homologous_region:
                self.in_vwfp1_homologous_region = True
        return self


# ---------------------------------------------------------------------------
# Stage 2-3: Evidence Items & Case/Family Records
# ---------------------------------------------------------------------------

class EvidenceItem(Wire):
    """Single traceable evidence item for 06A pathogenicity reassessment."""

    evidence_id: str
    allele_key: str
    category: EvidenceCategory
    code: str  # e.g. "PM2", "PS3", "PP3", "BS1", "BA1", "CLINVAR_LABEL", "HGMD_LABEL"
    direction: EvidenceDirection
    strength: EvidenceStrength
    # Deduplication identity across papers/databases (case_id / family_id / experiment_id)
    dedup_entity_key: str
    predictor_family: str | None = None  # e.g. "MISSENSE_INSILICO" for REVEL/AlphaMissense/CADD
    source_type: Literal[
        "ORIGINAL_PAPER",
        "COHORT_SUPPLEMENT",
        "CLINVAR_SCV",
        "HGMD_ENTRY",
        "REVIEW_PAPER",
        "GNOMAD",
        "PREDICTOR",
        "FUNCTIONAL_ASSAY",
    ]
    source_pmid: str | None = None
    source_locator: str  # page / table / row / SCV ID
    verbatim_quote: str | None = None
    granularity: EvidenceGranularity = "CASE_LEVEL"

    # Special guard flags
    is_database_label_only: bool = False
    depends_on_unconfirmed_phase: bool = False
    phase_status: PhaseStatus = "NOT_APPLICABLE"
    circular_subtype_source: bool = False  # True if subtype came from the variant-under-test
    functional_controls_adequate: bool | None = None
    low_coverage_or_insufficient_an: bool = False

    # Populated by deterministic 06A engine
    adopted: bool | None = None
    exclusion_reason: str | None = None

    @property
    def is_unconfirmed_pm3(self) -> bool:
        return self.phase_status == "UNCONFIRMED" and bool(
            re.match(r"PM3(?:$|[_\s-])", self.code.strip(), re.IGNORECASE)
        )

    @model_validator(mode="after")
    def _enforce_guard_flags(self) -> "EvidenceItem":
        if self.category == "DATABASE_LABEL" and not self.is_database_label_only:
            object.__setattr__(self, "is_database_label_only", True)
        if self.is_unconfirmed_pm3 and not self.depends_on_unconfirmed_phase:
            object.__setattr__(self, "depends_on_unconfirmed_phase", True)
        return self


class LabMeasurement(Wire):
    """Individual lab assay value preserving unit, method, LOD, and sampling context."""

    assay_name: Literal[
        "VWF:Ag",
        "VWF:RCo",
        "VWF:GPIbM",
        "VWF:GPIbR",
        "VWF:GPIb",
        "VWF:CB",
        "FVIII:C",
        "VWFpp",
        "VWFpp/VWF:Ag",
        "VWF:FVIIIB",
        "LD-RIPA",
        "HD-RIPA",
        "DDAVP_1H_4H_CLEARANCE",
        "PLATELET_COUNT",
        "OTHER",
    ]
    assay_name_raw: str | None = None
    value: float | None = None
    text_value: str | None = None
    unit: str | None = None  # e.g. "IU/mL", "IU/dL", "%", "ratio"
    lod: float | None = None  # Limit of detection in same unit
    status: ValueStatus = "OBSERVED"
    method: str | None = None
    pre_treatment: bool | None = None
    baseline_healthy: bool | None = None

    @model_validator(mode="before")
    @classmethod
    def _normalize_assay_name(cls, value: Any) -> Any:
        """Map known aliases to the closed enum while preserving source wording."""
        if not isinstance(value, dict):
            return value
        payload = dict(value)
        raw = payload.get("assay_name")
        if not isinstance(raw, str):
            return payload
        normalized = " ".join(raw.split()).replace("–", "-").replace("−", "-")
        normalized = re.sub(r"\s*/\s*", "/", normalized)
        alias_to_enum = {
            "vwf:ac": "OTHER",
            "vwf:act": "OTHER",
            "vwf:rco/vwf:ag": "OTHER",
            "vwf:cb/vwf:ag": "OTHER",
            "vwf:act/vwf:ag": "OTHER",
            "vwf:ac/vwf:ag": "OTHER",
            "vwf:activity/vwf:ag": "OTHER",
        }
        mapped = alias_to_enum.get(normalized.casefold())
        if mapped is not None:
            payload["assay_name"] = mapped
            payload["assay_name_raw"] = payload.get("assay_name_raw") or raw
            if not payload.get("method"):
                payload["method"] = f"Source assay label: {raw}"
        return payload

    def to_iu_per_ml(self) -> float | None:
        """Convert VWF/FVIII quantitative value to IU/mL when unit is known."""
        if self.value is None or self.status != "OBSERVED":
            return None
        if not self.unit:
            return None
        u = self.unit.strip().lower()
        if u in {"iu/ml", "u/ml"}:
            return self.value
        if u in {"iu/dl", "%", "u/dl", "percent"}:
            return self.value / 100.0
        return None


class MultimerResult(Wire):
    assay_method: str  # e.g. "in-house", "Hydragel", "SDS-agarose"
    status: ValueStatus = "OBSERVED"
    hmwm_status: Literal[
        "NORMAL",
        "REDUCED_OR_ABSENT",
        "ABSENT_ALL",
        "ABNORMAL_SUBBAND",
        "MISSING",
    ] = "MISSING"
    raw_text: str | None = None


class CaseFamilyRecord(Wire):
    """Traceable case/family record (Delivery #2) keeping original columns intact."""

    case_uid: str  # e.g. "BRNO_F38_P83" or "HOE_UPN189"
    cohort_id: str
    family_id: str | None = None
    patient_id: str | None = None
    granularity: EvidenceGranularity = "CASE_LEVEL"

    # Genetic context (multi-allele aware; never force single subtype onto allele)
    allele_keys: list[str] = Field(default_factory=list)
    raw_variants: list[str] = Field(default_factory=list)
    zygosity: Zygosity = "UNKNOWN"
    phase: PhaseStatus = "UNCONFIRMED"
    second_allele_present: bool | None = None
    gp1ba_excluded: bool | None = None
    targeted_2b_genetics_interpretable: bool = False
    targeted_2n_genetics_interpretable: bool = False
    is_target_variant_vus_under_test: bool = False

    # Clinical & lab context
    abo_group: str | None = None
    abnormal_bleeding_history: bool | None = None
    bleeding_score: float | None = None
    local_lln_iu_per_ml: float | None = None
    labs: list[LabMeasurement] = Field(default_factory=list)
    multimer_results: list[MultimerResult] = Field(default_factory=list)

    # Dual-preserved source classifications (never collapsed)
    lab_phenotype: str | None = None
    author_final_subtype: str | None = None

    # Provenance & deduplication
    source_pmid: str | None = None
    source_locator: str
    attachment_access_status: Literal["ACCESSIBLE", "PARTIAL", "UNAVAILABLE", "LOCAL_FILE"] = "LOCAL_FILE"
    cross_paper_overlap_ids: list[str] = Field(default_factory=list)
    merged_duplicate_locators: list[str] = Field(default_factory=list)
    source_footnotes: list[str] = Field(default_factory=list)
    # Original local PDF cells, including empty cells and repeated row locators.
    source_rows: list[dict[str, str]] = Field(default_factory=list)


# ---------------------------------------------------------------------------
# Stage 4: 06A Pathogenicity Card & 06B Case Subtype Card
# ---------------------------------------------------------------------------

class ExpertSignoff(Wire):
    signed_off: bool = False
    reviewer_1_id: str | None = None
    reviewer_1_conclusion: str | None = None
    reviewer_2_id: str | None = None
    reviewer_2_conclusion: str | None = None
    arbitrator_id: str | None = None
    final_conclusion: str | None = None
    disposition: ReviewDisposition = "PENDING"
    rationale: str | None = None
    timestamp_iso: str | None = None
    signed_by: str | None = None
    review_record_type: ReviewRecordType | None = None


class PathogenicityCard06A(Wire):
    """Delivery #1: Variant Evidence Card keyed by allele x subtype x inheritance."""

    card_id: str
    allele_key: str
    disease_subtype: DiseaseSubtypeScope
    inheritance_mode: InheritanceMode
    rule_set_id: RuleSetId
    rule_version: str
    rule_auto_executable: bool

    # Baseline database tags (reference only)
    baseline_clinvar_class: str | None = None
    baseline_hgmd_tag: str | None = None

    # Adopted & excluded evidence with explicit reasons
    adopted_evidence: list[EvidenceItem] = Field(default_factory=list)
    excluded_evidence: list[EvidenceItem] = Field(default_factory=list)

    # Official combination output
    combination_path: str
    candidate_class: PathogenicityClass
    status: ReassessmentStatus

    # Optional Tavtigian 2020 auxiliary research score (never overrides official rules)
    tavtigian_enabled: bool = True
    tavtigian_points: int | None = None
    tavtigian_auxiliary_class: PathogenicityClass | None = None

    # Conflicts, missing evidence & human review gate
    conflicts: list[str] = Field(default_factory=list)
    missing_evidence: list[str] = Field(default_factory=list)
    human_review_required: bool = False
    human_review_reasons: list[str] = Field(default_factory=list)
    expert_signoff: ExpertSignoff = Field(default_factory=ExpertSignoff)

    @model_validator(mode="after")
    def _enforce_06a_invariants(self) -> "PathogenicityCard06A":
        if self.conflicts and not self.human_review_required:
            raise ValueError("VWF_06A_CONFLICT_MUST_REQUIRE_HUMAN_REVIEW")
        if not self.rule_auto_executable and not self.human_review_required:
            raise ValueError("VWF_06A_NON_AUTO_RULE_MUST_REQUIRE_HUMAN_REVIEW")
        return self


class CaseSubtypeCard06B(Wire):
    """Delivery #2 Extension: Case-level VWD Subtyping Card (2021 ASH/ISTH/NHF/WFH)."""

    case_uid: str
    cohort_id: str
    allele_keys: list[str] = Field(default_factory=list)
    zygosity: Zygosity = "UNKNOWN"
    phase: PhaseStatus = "UNCONFIRMED"

    # Preserved source columns (never overwritten by agent)
    lab_phenotype: str | None = None
    author_final_subtype: str | None = None

    # Agent 06B output
    agent_candidate_subtype: SubtypeLabel
    confidence: SubtypeConfidence
    matched_guideline_recs: list[str] = Field(default_factory=list)
    supporting_findings: list[str] = Field(default_factory=list)
    missing_tests: list[str] = Field(default_factory=list)
    differential_notes: list[str] = Field(default_factory=list)
    human_review_required: bool = False
    human_review_reasons: list[str] = Field(default_factory=list)
    expert_signoff: ExpertSignoff = Field(default_factory=ExpertSignoff)

    # Decoupled provenance
    source_pmid: str | None = None
    source_locator: str
    attachment_access_status: Literal["ACCESSIBLE", "PARTIAL", "UNAVAILABLE", "LOCAL_FILE"] = "LOCAL_FILE"
    cross_paper_overlap_ids: list[str] = Field(default_factory=list)
    # Preserve source-specific findings when suspected shared patients count once.
    local_cohort_records: list[CaseFamilyRecord] = Field(default_factory=list)


# ---------------------------------------------------------------------------
# Delivery #3 & #4: Review Log, Receipts, Manifest & Pilot Summary
# ---------------------------------------------------------------------------

class ReviewConflictLogEntry(Wire):
    entry_id: str
    target_type: Literal["VARIANT_06A", "CASE_06B"]
    target_id: str
    conflict_categories: list[str]
    agent_candidate: str
    reviewer_1_opinion: str | None = None
    reviewer_2_opinion: str | None = None
    arbitration_note: str | None = None
    final_signed_conclusion: str | None = None
    signed_by: str | None = None
    signed_at_iso: str | None = None
    review_record_type: ReviewRecordType | None = None
    missing_evidence: list[str] = Field(default_factory=list)
    rule_version: str
    created_at_iso: str


class GatewayRouteSpec(Wire):
    """OpenAI-compatible LLM route spec (no hardcoded keys; never DashScope)."""

    base_url: str
    api_key_env: str = "BOYU_API_KEY"
    model_name: str = "deepseek-v4.1-flash"
    timeout_seconds: float = 90.0
    max_tokens: int = 8192
    temperature: float = 0.0

    @classmethod
    def from_env(cls) -> "GatewayRouteSpec":
        """Build an LLM route from explicit environment configuration."""
        base_url = os.environ.get("VWF_LLM_BASE_URL", "").strip()
        if not base_url:
            raise ValueError("VWF_LLM_BASE_URL is required for live LLM execution")
        if "dashscope" in base_url.lower():
            raise ValueError(
                "POLICY_VIOLATION: DashScope endpoint is prohibited; use configured gateway."
            )

        configured_api_key_env = os.environ.get("VWF_LLM_API_KEY_ENV")
        api_key_env = (configured_api_key_env or "BOYU_API_KEY").strip()
        if not api_key_env:
            api_key_env = "BOYU_API_KEY"
        if (
            configured_api_key_env is None
            and not os.environ.get(api_key_env)
            and os.environ.get("OPENAI_API_KEY")
        ):
            api_key_env = "OPENAI_API_KEY"

        timeout = float(os.environ.get("VWF_LLM_TIMEOUT", "90.0"))
        return cls(
            base_url=base_url,
            api_key_env=api_key_env,
            model_name=os.environ.get("VWF_LLM_MODEL", "deepseek-v4.1-flash"),
            timeout_seconds=timeout,
        )


class TechnicalCallReceipt(Wire):
    call_key: str
    stage: str
    status: CallOutcomeStatus
    requested_model: str
    reported_model: str | None = None
    request_sha256: str
    response_sha256: str | None = None
    finish_reason: str | None = None
    prompt_tokens: int | None = None
    completion_tokens: int | None = None
    reasoning_tokens: int | None = None
    error_code: str | None = None
    error_message: str | None = None
    elapsed_seconds: float = 0.0


class RunManifest(Wire):
    manifest_version: Literal["v0.1"] = "v0.1"
    run_id: str
    generated_at_iso: str
    execution_mode: Literal["deterministic", "live_llm"]
    frozen_rules: dict[str, str]
    input_file_hashes: dict[str, str] = Field(default_factory=dict)
    n_alleles: int
    n_cases: int
    n_06a_cards: int
    n_06b_cards: int


class PilotSummaryReport(Wire):
    """Delivery #4: Pilot metrics separating DB labels, traceable cases, & sign-off."""

    run_id: str
    baseline_vus_denominator: int
    # 06A VUS reassessment outcomes (strictly separating pending vs retained VUS)
    candidate_upgraded_p_lp: int
    expert_signed_upgraded_p_lp: int
    expert_signed_retained_vus: int
    expert_signed_b_lb: int
    reassessment_pending_count: int
    needs_human_review_06a_count: int

    # 06B subtyping outcomes (strictly separated per Fable/Excel)
    new_db_subtype_label_count: int
    traceable_case_evidence_count: int
    expert_confirmed_subtype_count: int
    unclassified_or_needs_review_06b_count: int

    # Error & audit metrics
    false_upgrade_count: int
    false_subtyping_count: int
    undetermined_06a_count: int
    undetermined_06b_count: int
    vwfp1_flagged_allele_count: int
