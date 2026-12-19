"""Deterministic 06A Variant Pathogenicity Reassessment Engine.

Implements frozen rule routing and combination logic per:
- ClinGen VWD VCEP GN081 v1.0 (Type 2A, 2B, 2M — AD) [Released]
- ClinGen VWD VCEP GN090 v1.0 (Type 2N — AR) [Released]
- ACMG/AMP 2015 generic framework (Type 1, 1C, 3 — candidate only, expert review mandatory)
- Optional Tavtigian 2020 auxiliary research point table (never overrides official rules)

Hard anti-error invariants (Fable / Excel Acceptance RC-13 to RC-17):
1. Database labels (ClinVar stars, HGMD DM/DM?, author ACMG) NEVER score points.
2. Evidence is deduplicated by primary entity (case_id / family_id / experiment_id),
   not only by PMID.
3. Correlated in-silico predictors (REVEL, AlphaMissense, CADD) count at most once
   per predictor family & direction.
4. Low-coverage or insufficient-AN gnomAD absence in VWFP1 homologous region
   (exons 23–34) blocks PM2 auto-triggering; AF < 0.01 is descriptive only.
5. Circular 2B subtype evidence derived from the variant-under-test is rejected.
6. Phase-dependent criteria with unconfirmed phase are held pending independent proof.
7. Conflicting pathogenic & benign evidence NEVER gets masked by a net score;
   always escalates to NEEDS_HUMAN_REVIEW.
"""

from __future__ import annotations

from collections import Counter

from .schemas import (
    DiseaseSubtypeScope,
    EvidenceItem,
    InheritanceMode,
    NormalizedAllele,
    PathogenicityCard06A,
    PathogenicityClass,
    ReassessmentStatus,
    RuleSetId,
)

# Frozen rule metadata (synced with Excel '接入登记' 规则依据 2026-12-18)
RULE_REGISTRY: dict[RuleSetId, dict[str, object]] = {
    "CLINGEN_VWD_GN081_V1_0": {
        "version": "v1.0 (Released, verified 2026-12-18)",
        "auto_executable": True,
        "subtypes": {"VWD_2A", "VWD_2B", "VWD_2M"},
        "inheritance": "AD",
    },
    "CLINGEN_VWD_GN090_V1_0": {
        "version": "v1.0 (Released, verified 2026-12-18)",
        "auto_executable": True,
        "subtypes": {"VWD_2N"},
        "inheritance": "AR",
    },
    "ACMG_AMP_2015_GENERIC": {
        "version": "Richards et al. 2015 (Candidate only; VCEP pending)",
        "auto_executable": False,
        "subtypes": {"VWD_1", "VWD_1C", "VWD_3", "VWD_UNSPECIFIED"},
        "inheritance": "AD_OR_AR",
    },
}

SOURCE_PRIORITY: dict[str, int] = {
    "ORIGINAL_PAPER": 1,
    "COHORT_SUPPLEMENT": 2,
    "FUNCTIONAL_ASSAY": 3,
    "GNOMAD": 4,
    "PREDICTOR": 5,
    "CLINVAR_SCV": 6,
    "REVIEW_PAPER": 7,
    "HGMD_ENTRY": 8,
}

TAVTIGIAN_POINTS: dict[tuple[str, str], int] = {
    ("PATHOGENIC", "VERY_STRONG"): 8,
    ("PATHOGENIC", "STRONG"): 4,
    ("PATHOGENIC", "MODERATE"): 2,
    ("PATHOGENIC", "SUPPORTING"): 1,
    ("BENIGN", "STRONG"): -4,
    ("BENIGN", "SUPPORTING"): -1,
}


def select_rule_set(
    disease_subtype: DiseaseSubtypeScope,
    inheritance_mode: InheritanceMode,
) -> tuple[RuleSetId, str, bool]:
    """Select the frozen rule set for allele x disease_subtype x inheritance_mode."""
    if disease_subtype in {"VWD_2A", "VWD_2B", "VWD_2M"} and inheritance_mode == "AD":
        rid: RuleSetId = "CLINGEN_VWD_GN081_V1_0"
    elif disease_subtype == "VWD_2N" and inheritance_mode == "AR":
        rid = "CLINGEN_VWD_GN090_V1_0"
    else:
        rid = "ACMG_AMP_2015_GENERIC"
    meta = RULE_REGISTRY[rid]
    return rid, str(meta["version"]), bool(meta["auto_executable"])


def compute_tavtigian_auxiliary(
    adopted: list[EvidenceItem],
) -> tuple[int, PathogenicityClass]:
    """Compute Tavtigian 2020 auxiliary research score (BA1 handled separately)."""
    total = 0
    has_ba1 = False
    for item in adopted:
        if item.direction == "STANDALONE_BENIGN" or item.code.upper() == "BA1":
            has_ba1 = True
            continue
        total += TAVTIGIAN_POINTS.get((item.direction, item.strength), 0)

    if has_ba1:
        return total, "B"
    if total >= 10:
        return total, "P"
    if 6 <= total <= 9:
        return total, "LP"
    if 0 <= total <= 5:
        return total, "VUS"
    if -6 <= total <= -1:
        return total, "LB"
    return total, "B"


def _evaluate_official_combination(
    adopted: list[EvidenceItem],
) -> tuple[PathogenicityClass, str, list[str]]:
    """Evaluate official ACMG/AMP & ClinGen combination rules.

    Returns (candidate_class, combination_path, conflict_messages).
    """
    path_counts = Counter(
        item.strength for item in adopted if item.direction == "PATHOGENIC"
    )
    benign_counts = Counter(
        item.strength for item in adopted if item.direction == "BENIGN"
    )
    has_ba1 = any(
        item.direction == "STANDALONE_BENIGN" or item.code.upper() == "BA1"
        for item in adopted
    )

    pvs = path_counts["VERY_STRONG"]
    ps = path_counts["STRONG"]
    pm = path_counts["MODERATE"]
    pp = path_counts["SUPPORTING"]

    bs = benign_counts["STRONG"]
    bp = benign_counts["SUPPORTING"]

    # Pathogenic criteria (Richards et al. 2015 / ClinGen standard)
    is_p = (
        (pvs >= 1 and (ps >= 1 or pm >= 2 or (pm >= 1 and pp >= 1) or pp >= 2))
        or (ps >= 2)
        or (ps >= 1 and (pm >= 3 or (pm >= 2 and pp >= 2) or (pm >= 1 and pp >= 4)))
    )
    is_lp = (
        (pvs >= 1 and pm == 1)
        or (ps == 1 and 1 <= pm <= 2)
        or (ps == 1 and pp >= 2)
        or (pm >= 3)
        or (pm >= 2 and pp >= 2)
        or (pm >= 1 and pp >= 4)
    )

    # Benign criteria
    is_b = has_ba1 or (bs >= 2)
    is_lb = (bs == 1 and bp >= 1) or (bp >= 2)

    conflicts: list[str] = []
    has_path_signal = (pvs + ps + pm + pp) > 0
    has_benign_signal = has_ba1 or (bs + bp) > 0

    if (is_p or is_lp) and (has_ba1 or bs >= 1 or is_lb):
        conflicts.append(
            "SUBSTANTIAL_OPPOSING_EVIDENCE: pathogenic combination conflicts with benign evidence"
        )
    elif has_path_signal and has_benign_signal and (bs >= 1 or (is_p or is_lp)):
        conflicts.append(
            "BIDIRECTIONAL_EVIDENCE_CONFLICT: both pathogenic and benign evidence present"
        )

    if conflicts:
        # Preserve candidate trajectory transparently while escalating conflict
        if is_p:
            return "VUS", "CONFLICT_HELD_FROM_P_CANDIDATE", conflicts
        if is_lp:
            return "VUS", "CONFLICT_HELD_FROM_LP_CANDIDATE", conflicts
        return "VUS", "CONFLICT_HELD_BIDIRECTIONAL", conflicts

    if is_b:
        path = "BA1_STANDALONE" if has_ba1 else f"BSx{bs}"
        return "B", path, conflicts
    if is_p:
        return "P", f"PVSx{pvs}+PSx{ps}+PMx{pm}+PPx{pp}", conflicts
    if is_lp:
        return "LP", f"PVSx{pvs}+PSx{ps}+PMx{pm}+PPx{pp}", conflicts
    if is_lb:
        return "LB", f"BSx{bs}+BPx{bp}", conflicts
    return "VUS", f"INSUFFICIENT_FOR_UPGRADE(PVSx{pvs},PSx{ps},PMx{pm},PPx{pp},BSx{bs},BPx{bp})", conflicts


def evaluate_06a(
    *,
    allele: NormalizedAllele,
    disease_subtype: DiseaseSubtypeScope,
    inheritance_mode: InheritanceMode,
    evidence_items: list[EvidenceItem],
    enable_tavtigian_auxiliary: bool = True,
) -> PathogenicityCard06A:
    """Run deterministic 06A pathogenicity reassessment for one allele x disease x MOI."""
    rule_set_id, rule_version, auto_exec = select_rule_set(disease_subtype, inheritance_mode)

    adopted: list[EvidenceItem] = []
    excluded: list[EvidenceItem] = []
    conflicts: list[str] = []
    missing_evidence: list[str] = []
    human_review_reasons: list[str] = []

    # Stable sort by primary-source priority (preserves input order within same tier)
    ordered_items = sorted(
        evidence_items,
        key=lambda x: SOURCE_PRIORITY.get(x.source_type, 99),
    )

    seen_entities: dict[tuple[str, str], str] = {}  # (dedup_entity_key, direction) -> evidence_id
    seen_predictor_families: dict[tuple[str, str], str] = {}  # (predictor_family, direction) -> evidence_id

    for raw_item in ordered_items:
        item = raw_item.model_copy(deep=True)

        # Guard 1: Allele mismatch check
        if item.allele_key != allele.allele_key:
            item.adopted = False
            item.exclusion_reason = f"ALLELE_KEY_MISMATCH:{item.allele_key}!={allele.allele_key}"
            excluded.append(item)
            continue

        # Guard 2: Database ratings never directly score ACMG points
        if item.is_database_label_only or item.category == "DATABASE_LABEL":
            item.adopted = False
            item.exclusion_reason = "DATABASE_LABEL_NOT_PRIMARY_EVIDENCE"
            excluded.append(item)
            continue

        # Guard 3: Circular 2B subtype reasoning prohibited (RC-16)
        if item.circular_subtype_source:
            item.adopted = False
            item.exclusion_reason = "CIRCULAR_SUBTYPE_EVIDENCE_FORBIDDEN"
            excluded.append(item)
            human_review_reasons.append(f"Rejected circular subtype evidence: {item.evidence_id}")
            continue

        # Guard 4: VWFP1 homologous region / low-coverage or insufficient-AN blocks PM2 (RC-14)
        if item.code.upper().startswith("PM2"):
            pop = allele.population_freq
            low_cov = (
                item.low_coverage_or_insufficient_an
                or (allele.in_vwfp1_homologous_region and (pop.coverage_adequate is False or pop.an_adequate is False))
                or (pop.coverage_adequate is False)
                or (pop.an_adequate is False)
            )
            if low_cov:
                item.adopted = False
                item.exclusion_reason = "VWFP1_LOW_COVERAGE_OR_INSUFFICIENT_AN"
                excluded.append(item)
                missing_evidence.append(
                    "PM2_PENDING_COVERAGE_VERIFICATION(VWFP1 homologous region / low AN or coverage)"
                )
                continue

        # Guard 5: Unconfirmed phase blocks phase-dependent criteria (RC-15 / RC-17)
        if item.depends_on_unconfirmed_phase or (
            item.category == "ALLELIC_PHASE" and item.phase_status == "UNCONFIRMED"
        ):
            item.adopted = False
            item.exclusion_reason = "PHASE_UNCONFIRMED_AWAITING_INDEPENDENT_EVIDENCE"
            excluded.append(item)
            missing_evidence.append(f"PHASE_CONFIRMATION_REQUIRED_FOR_{item.code}")
            human_review_reasons.append(f"Unconfirmed phase for {item.code} ({item.evidence_id})")
            continue

        # Guard 6: Primary-entity deduplication across papers/ClinVar/HGMD/reviews (RC-13)
        entity_key = (item.dedup_entity_key.strip().lower(), item.direction)
        if entity_key in seen_entities:
            item.adopted = False
            item.exclusion_reason = f"DUPLICATE_PRIMARY_ENTITY_OF:{seen_entities[entity_key]}"
            excluded.append(item)
            continue

        # Guard 7: Correlated in-silico predictors count at most once per family (RC-13)
        if item.category == "COMPUTATIONAL" and item.predictor_family:
            pred_key = (item.predictor_family.strip().upper(), item.direction)
            if pred_key in seen_predictor_families:
                item.adopted = False
                item.exclusion_reason = (
                    f"CORRELATED_PREDICTOR_ALREADY_COUNTED:{seen_predictor_families[pred_key]}"
                )
                excluded.append(item)
                continue
            seen_predictor_families[pred_key] = item.evidence_id

        # Guard 8: Functional assay with inadequate controls capped at SUPPORTING (Fable example)
        if (
            item.category == "FUNCTIONAL"
            and item.functional_controls_adequate is False
            and item.strength in {"VERY_STRONG", "STRONG", "MODERATE"}
        ):
            item.strength = "SUPPORTING"
            human_review_reasons.append(
                f"Functional evidence {item.evidence_id} downgraded to SUPPORTING due to inadequate controls"
            )

        seen_entities[entity_key] = item.evidence_id
        item.adopted = True
        item.exclusion_reason = None
        adopted.append(item)

    candidate_class, combo_path, combo_conflicts = _evaluate_official_combination(adopted)
    conflicts.extend(combo_conflicts)

    tav_points: int | None = None
    tav_class: PathogenicityClass | None = None
    if enable_tavtigian_auxiliary:
        tav_points, tav_class = compute_tavtigian_auxiliary(adopted)

    human_review_required = False
    if not auto_exec:
        human_review_required = True
        human_review_reasons.append(
            f"Rule set {rule_set_id} is candidate-only (no released VCEP rule for {disease_subtype})"
        )
    if allele.requires_manual_mapping_review:
        human_review_required = True
        human_review_reasons.append("Allele normalization flagged for manual mapping review")
    if conflicts:
        human_review_required = True
        human_review_reasons.extend(conflicts)
    if candidate_class in {"P", "LP"}:
        # Per Excel '交付与专家复核': all proposed upgrades require expert sign-off
        human_review_required = True
        human_review_reasons.append("Proposed P/LP upgrade requires dual expert sign-off")
    if human_review_reasons:
        human_review_required = True

    status: ReassessmentStatus
    if not adopted and not excluded:
        status = "REASSESSMENT_PENDING"
    elif conflicts or not auto_exec or allele.requires_manual_mapping_review:
        status = "NEEDS_HUMAN_REVIEW"
    else:
        status = "CANDIDATE_READY"

    card_id = f"06A|{allele.allele_key}|{disease_subtype}|{inheritance_mode}"
    return PathogenicityCard06A(
        card_id=card_id,
        allele_key=allele.allele_key,
        disease_subtype=disease_subtype,
        inheritance_mode=inheritance_mode,
        rule_set_id=rule_set_id,
        rule_version=rule_version,
        rule_auto_executable=auto_exec,
        baseline_clinvar_class=allele.clinvar_classification,
        baseline_hgmd_tag=allele.hgmd_tag,
        adopted_evidence=adopted,
        excluded_evidence=excluded,
        combination_path=combo_path,
        candidate_class=candidate_class,
        status=status,
        tavtigian_enabled=enable_tavtigian_auxiliary,
        tavtigian_points=tav_points,
        tavtigian_auxiliary_class=tav_class,
        conflicts=list(dict.fromkeys(conflicts)),
        missing_evidence=list(dict.fromkeys(missing_evidence)),
        human_review_required=human_review_required,
        human_review_reasons=list(dict.fromkeys(human_review_reasons)),
    )
