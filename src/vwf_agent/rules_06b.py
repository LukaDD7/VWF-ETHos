"""Deterministic 06B Case-Level VWD Subtyping Engine.

Implements ASH/ISTH/NHF/WFH 2021 VWD Diagnostic Guidelines (Recs 6–11) and
2021 Management Guidelines (Table 1 for Type 3).

Core invariants (Fable / Excel Acceptance UC-10, UC-11, UC-12, RC-16, RC-17):
- Runs strictly per-case (never assigns cohort/variant-summary averages to a case).
- Always preserves `lab_phenotype` and `author_final_subtype` separately.
- Never confirms a subtype from a protein domain hint alone.
- Never confirms 2B from A1 VUS, thrombocytopenia, or LD-RIPA alone; prevents
  circular 2B confirmation using a VUS-under-test and flags GP1BA differential.
- Keeps case-level 2N phenotype support independent of single-allele 06A VUS status.
"""

from __future__ import annotations

from .schemas import (
    CaseFamilyRecord,
    CaseSubtypeCard06B,
    LabMeasurement,
    SubtypeConfidence,
    SubtypeLabel,
)


def _find_lab(case: CaseFamilyRecord, names: tuple[str, ...]) -> LabMeasurement | None:
    for name in names:
        for lab in case.labs:
            if lab.assay_name == name:
                return lab
    return None


def _is_near_undetectable(lab: LabMeasurement | None) -> bool:
    if lab is None:
        return False
    if lab.status in {"BELOW_LOD", "ZERO"}:
        return True
    iu_ml = lab.to_iu_per_ml()
    if iu_ml is not None and iu_ml < 0.05:
        return True
    return False


def _hmwm_summary(case: CaseFamilyRecord) -> str:
    """Summarize multimer HMWM findings across available assays."""
    if not case.multimer_results:
        return "MISSING"
    statuses = [m.hmwm_status for m in case.multimer_results if m.status == "OBSERVED"]
    if not statuses:
        return "MISSING"
    if all(s == "ABSENT_ALL" for s in statuses):
        return "ABSENT_ALL"
    if any(s in {"REDUCED_OR_ABSENT", "ABNORMAL_SUBBAND"} for s in statuses):
        return "REDUCED_OR_ABSENT"
    if all(s == "NORMAL" for s in statuses):
        return "NORMAL"
    return "MIXED"


def evaluate_06b(case: CaseFamilyRecord) -> CaseSubtypeCard06B:
    """Run deterministic 06B VWD case subtyping per 2021 ASH/ISTH/NHF/WFH guidelines."""
    findings: list[str] = []
    recs: list[str] = []
    missing_tests: list[str] = []
    differentials: list[str] = []
    review_reasons: list[str] = []

    # Guard 1: Non-case-level granularity cannot be subtyped as an individual patient
    if case.granularity in {"VARIANT_SUMMARY", "COHORT_SUMMARY"}:
        return CaseSubtypeCard06B(
            case_uid=case.case_uid,
            cohort_id=case.cohort_id,
            allele_keys=list(case.allele_keys),
            zygosity=case.zygosity,
            phase=case.phase,
            lab_phenotype=case.lab_phenotype,
            author_final_subtype=case.author_final_subtype,
            agent_candidate_subtype="NEEDS_REVIEW",
            confidence="NEEDS_REVIEW",
            missing_tests=["INDIVIDUAL_CASE_LEVEL_LABS_REQUIRED"],
            human_review_required=True,
            human_review_reasons=[
                f"Source granularity is {case.granularity}; cohort/variant averages cannot be applied to an individual case"
            ],
            source_pmid=case.source_pmid,
            source_locator=case.source_locator,
            attachment_access_status=case.attachment_access_status,
        )

    vwf_ag = _find_lab(case, ("VWF:Ag",))
    vwf_act = _find_lab(case, ("VWF:GPIbM", "VWF:GPIbR", "VWF:GPIb", "VWF:RCo"))
    vwf_cb = _find_lab(case, ("VWF:CB",))
    fviii = _find_lab(case, ("FVIII:C",))
    vwfpp_ratio = _find_lab(case, ("VWFpp/VWF:Ag",))
    vwfpp = _find_lab(case, ("VWFpp",))
    fviiib = _find_lab(case, ("VWF:FVIIIB",))
    ld_ripa = _find_lab(case, ("LD-RIPA",))
    ddavp = _find_lab(case, ("DDAVP_1H_4H_CLEARANCE",))
    plt = _find_lab(case, ("PLATELET_COUNT",))

    ag_iu = vwf_ag.to_iu_per_ml() if vwf_ag else None
    act_iu = vwf_act.to_iu_per_ml() if vwf_act else None
    cb_iu = vwf_cb.to_iu_per_ml() if vwf_cb else None
    fviii_iu = fviii.to_iu_per_ml() if fviii else None
    hmwm = _hmwm_summary(case)

    act_ag_ratio: float | None = None
    if ag_iu is not None and ag_iu > 0 and act_iu is not None:
        act_ag_ratio = act_iu / ag_iu

    cb_ag_ratio: float | None = None
    if ag_iu is not None and ag_iu > 0 and cb_iu is not None:
        cb_ag_ratio = cb_iu / ag_iu

    fviii_ag_ratio: float | None = None
    if ag_iu is not None and ag_iu > 0 and fviii_iu is not None:
        fviii_ag_ratio = fviii_iu / ag_iu

    vwfpp_ag_ratio: float | None = None
    if vwfpp_ratio and vwfpp_ratio.status == "OBSERVED" and vwfpp_ratio.value is not None:
        vwfpp_ag_ratio = vwfpp_ratio.value
    elif vwfpp and vwfpp.to_iu_per_ml() is not None and ag_iu is not None and ag_iu > 0:
        vwfpp_ag_ratio = vwfpp.to_iu_per_ml() / ag_iu  # type: ignore[operator]

    # ------------------------------------------------------------------
    # Rule 1: Type 3 (2021 Management Guideline Table 1)
    # Near-undetectable pre-treatment VWF:Ag and activity
    # ------------------------------------------------------------------
    if _is_near_undetectable(vwf_ag) and (
        vwf_act is None or _is_near_undetectable(vwf_act)
    ):
        recs.append("2021_VWD_MGMT_TABLE1_TYPE3")
        findings.append("Near-undetectable VWF:Ag and activity")
        if hmwm == "ABSENT_ALL":
            findings.append("All VWF multimers absent")
        if fviii_iu is not None and fviii_iu < 0.20:
            findings.append(f"Markedly reduced FVIII:C ({fviii_iu:.2f} IU/mL)")
        if case.zygosity in {"SINGLE_VARIANT_ONLY", "NO_VARIANT_DETECTED"}:
            review_reasons.append(
                "Clear Type 3 lab phenotype with incomplete genetic explanation (missing second allele does not exclude Type 3)"
            )
        if vwf_ag and vwf_ag.pre_treatment is False:
            review_reasons.append("Sample not confirmed pre-treatment")
            return _build_card(
                case, "NEEDS_REVIEW", "NEEDS_REVIEW", recs, findings,
                ["PRE_TREATMENT_BASELINE_VWF_PANEL"], differentials, True, review_reasons
            )
        return _build_card(
            case, "TYPE_3", "CONFIRMED_CANDIDATE", recs, findings,
            missing_tests, differentials, bool(review_reasons), review_reasons
        )

    # ------------------------------------------------------------------
    # Rule 2: Type 2N (2021 Diagnostic Guideline Rec 11)
    # Disproportionately low FVIII:C/VWF:Ag + VWF:FVIIIB or interpretable genetics
    # ------------------------------------------------------------------
    fviiib_impaired = (
        fviiib is not None
        and fviiib.status in {"OBSERVED", "BELOW_LOD", "ZERO"}
        and (
            fviiib.status in {"BELOW_LOD", "ZERO"}
            or (fviiib.value is not None and fviiib.value < 0.70 and (fviiib.unit or "").lower() in {"ratio", "iu/ml", ""})
            or (fviiib.text_value is not None and any(k in fviiib.text_value.lower() for k in ("impaired", "reduced", "absent", "low", "abnormal")))
        )
    )
    disproportionate_fviii = fviii_ag_ratio is not None and fviii_ag_ratio < 0.60

    if fviiib_impaired or (disproportionate_fviii and case.targeted_2n_genetics_interpretable):
        recs.append("2021_VWD_DIAG_REC11_TYPE2N")
        differentials.append("Exclude mild Hemophilia A (F8)")
        if fviiib_impaired:
            findings.append("Impaired VWF:FVIIIB binding assay supports Type 2N phenotype")
        if disproportionate_fviii:
            findings.append(f"Disproportionately low FVIII:C/VWF:Ag ratio ({fviii_ag_ratio:.2f})")
        if case.phase == "UNCONFIRMED" or case.second_allele_present is False:
            review_reasons.append(
                "Case 2N phenotype supported independently; genetic second allele/phase confirmation still pending for 06A"
            )
        return _build_card(
            case, "TYPE_2N", "CONFIRMED_CANDIDATE", recs, findings,
            missing_tests, differentials, bool(review_reasons), review_reasons
        )
    elif disproportionate_fviii:
        recs.append("2021_VWD_DIAG_REC11_TYPE2N")
        findings.append(f"Disproportionately low FVIII:C/VWF:Ag ratio ({fviii_ag_ratio:.2f})")
        differentials.append("Differentiate Type 2N from mild Hemophilia A")
        missing_tests.append("VWF:FVIIIB_OR_INTERPRETABLE_TARGETED_2N_GENETICS")
        return _build_card(
            case, "SUSPECTED_2N", "SUSPECTED", recs, findings,
            missing_tests, differentials, True, ["FVIII:C/VWF:Ag low alone cannot confirm 2N"]
        )

    # ------------------------------------------------------------------
    # Rule 3: Type 2B / 2A / 2M (2021 Diagnostic Guideline Recs 8–10)
    # ------------------------------------------------------------------
    ld_ripa_enhanced = (
        ld_ripa is not None
        and ld_ripa.status == "OBSERVED"
        and (
            (ld_ripa.text_value is not None and any(k in ld_ripa.text_value.lower() for k in ("enhanced", "increased", "positive", "hyper")))
            or (ld_ripa.value is not None and ld_ripa.value >= 20.0)
        )
    )
    thrombocytopenia = (
        plt is not None
        and plt.status == "OBSERVED"
        and plt.value is not None
        and plt.value < 150.0
    )

    # 3A: Suspected or confirmed Type 2B (Rec 10)
    if ld_ripa_enhanced or case.targeted_2b_genetics_interpretable:
        recs.append("2021_VWD_DIAG_REC10_TYPE2B")
        differentials.append("Exclude GP1BA-related platelet-type VWD (PT-VWD)")
        if ld_ripa_enhanced:
            findings.append("Enhanced low-dose RIPA observed")
        if thrombocytopenia:
            findings.append("Thrombocytopenia noted")

        # Anti-circularity guard (RC-16): cannot confirm 2B using a VUS-under-test alone
        if case.targeted_2b_genetics_interpretable and not case.is_target_variant_vus_under_test:
            findings.append("Interpretable targeted genetic testing confirms Type 2B")
            return _build_card(
                case, "TYPE_2B", "CONFIRMED_CANDIDATE", recs, findings,
                missing_tests, differentials, False, review_reasons
            )
        if ld_ripa_enhanced and case.gp1ba_excluded is True and not case.is_target_variant_vus_under_test:
            findings.append("Enhanced LD-RIPA with GP1BA PT-VWD excluded")
            return _build_card(
                case, "TYPE_2B", "CONFIRMED_CANDIDATE", recs, findings,
                missing_tests, differentials, True,
                ["2021 Guideline Rec 10 prefers interpretable targeted genetic testing over LD-RIPA alone"]
            )
        missing_tests.extend([
            "INTERPRETABLE_TARGETED_2B_GENETIC_TESTING",
            "GP1BA_EXCLUSION_FOR_PLATELET_TYPE_VWD",
        ])
        review_reasons.append(
            "Single 2B clue (A1 VUS / LD-RIPA / thrombocytopenia) cannot confirm 2B; circular VUS usage prohibited"
        )
        return _build_card(
            case, "SUSPECTED_2B", "SUSPECTED", recs, findings,
            missing_tests, differentials, True, review_reasons
        )

    # 3B: Low activity/antigen ratio (< 0.7) -> Type 2A vs 2B vs 2M (Recs 8–9)
    if act_ag_ratio is not None and act_ag_ratio < 0.70:
        recs.append("2021_VWD_DIAG_REC8_REC9_TYPE2_RATIO")
        findings.append(f"Platelet-dependent activity/VWF:Ag ratio < 0.7 ({act_ag_ratio:.2f})")

        if hmwm == "REDUCED_OR_ABSENT":
            findings.append("HMWM reduced or absent on multimer analysis")
            # Cannot distinguish 2A vs 2B without discriminative evidence (Rec 10)
            if ld_ripa is not None and ld_ripa.status == "OBSERVED" and not ld_ripa_enhanced:
                findings.append("Low-dose RIPA not enhanced (argues against 2B)")
                recs.append("2021_VWD_DIAG_REC10_2A_VS_2B")
                return _build_card(
                    case, "TYPE_2A", "CONFIRMED_CANDIDATE", recs, findings,
                    missing_tests, differentials, False, review_reasons
                )
            missing_tests.append("DISCRIMINATIVE_2A_VS_2B_TEST(targeted_genetics_or_LD_RIPA)")
            differentials.append("Must distinguish Type 2A from Type 2B per Rec 10")
            review_reasons.append(
                "Low activity/Ag ratio + reduced HMWM supports 2A/2B, but cannot choose between 2A and 2B without discriminative evidence"
            )
            return _build_card(
                case, "SUSPECTED_2A_OR_2B", "SUSPECTED", recs, findings,
                missing_tests, differentials, True, review_reasons
            )

        if hmwm == "NORMAL":
            findings.append("HMWM preserved on multimer analysis")
            return _build_card(
                case, "TYPE_2M", "CONFIRMED_CANDIDATE", recs, findings,
                missing_tests, differentials, False, review_reasons
            )

        # Missing multimer -> cannot distinguish 2A / 2B / 2M
        missing_tests.extend(["VWF_MULTIMER_ANALYSIS", "VWF:CB_RATIO"])
        review_reasons.append(
            "Low activity/Ag ratio without multimer analysis cannot confirm 2A, 2B, or 2M"
        )
        return _build_card(
            case, "NEEDS_REVIEW", "NEEDS_REVIEW", recs, findings,
            missing_tests, differentials, True, review_reasons
        )

    # 3C: Isolated collagen-binding defect (Type 2M-CB)
    if cb_ag_ratio is not None and cb_ag_ratio < 0.70 and hmwm == "NORMAL":
        recs.append("2021_VWD_DIAG_REC8_REC9_TYPE2M_CB")
        findings.append(f"Low VWF:CB/VWF:Ag ({cb_ag_ratio:.2f}) with preserved HMWM")
        return _build_card(
            case, "TYPE_2M", "CONFIRMED_CANDIDATE", recs, findings,
            missing_tests, differentials, False, review_reasons
        )

    # ------------------------------------------------------------------
    # Rule 4: Type 1 / 1C (2021 Diagnostic Guideline Recs 6–7)
    # ------------------------------------------------------------------
    lln = case.local_lln_iu_per_ml if case.local_lln_iu_per_ml is not None else 0.50
    min_level = min([v for v in (ag_iu, act_iu) if v is not None], default=None)

    if min_level is not None and (act_ag_ratio is None or act_ag_ratio >= 0.70):
        meets_type1 = (min_level < 0.30) or (
            min_level < lln and case.abnormal_bleeding_history is True
        )
        if meets_type1:
            recs.append("2021_VWD_DIAG_REC6_TYPE1")
            findings.append(f"Proportional VWF reduction (min level {min_level:.2f} IU/mL)")

            if (vwf_ag and vwf_ag.baseline_healthy is False) or (
                vwf_act and vwf_act.baseline_healthy is False
            ):
                review_reasons.append("Not confirmed at baseline healthy state")
                return _build_card(
                    case, "NEEDS_REVIEW", "NEEDS_REVIEW", recs, findings,
                    ["REPEAT_BASELINE_HEALTHY_VWF_PANEL"], differentials, True, review_reasons
                )

            # Check Type 1C (Rec 7)
            ddavp_accelerated = (
                ddavp is not None
                and ddavp.status == "OBSERVED"
                and ddavp.text_value is not None
                and any(k in ddavp.text_value.lower() for k in ("accelerated", "rapid", "1c", "clearance"))
            )
            if ddavp_accelerated:
                recs.append("2021_VWD_DIAG_REC7_TYPE1C")
                findings.append("DDAVP 1h/4h demonstrates accelerated VWF clearance")
                return _build_card(
                    case, "TYPE_1C", "CONFIRMED_CANDIDATE", recs, findings,
                    missing_tests, differentials, False, review_reasons
                )
            if vwfpp_ag_ratio is not None and vwfpp_ag_ratio >= 3.0:
                recs.append("2021_VWD_DIAG_REC7_TYPE1C")
                findings.append(f"Elevated VWFpp/VWF:Ag ratio ({vwfpp_ag_ratio:.2f}) suggests accelerated clearance")
                missing_tests.append("DDAVP_1H_4H_CLEARANCE_TRIAL")
                review_reasons.append("Elevated VWFpp/VWF:Ag alone outputs suspected 1C; confirm via DDAVP 1h/4h")
                return _build_card(
                    case, "SUSPECTED_1C", "SUSPECTED", recs, findings,
                    missing_tests, differentials, True, review_reasons
                )

            return _build_card(
                case, "TYPE_1", "CONFIRMED_CANDIDATE", recs, findings,
                missing_tests, differentials, False, review_reasons
            )

        if min_level < lln and case.abnormal_bleeding_history is None:
            missing_tests.append("ABNORMAL_BLEEDING_HISTORY_ASSESSMENT")
            review_reasons.append(
                f"VWF level {min_level:.2f} IU/mL is between 0.30 and {lln:.2f} without bleeding history"
            )
            return _build_card(
                case, "NEEDS_REVIEW", "NEEDS_REVIEW", recs, findings,
                missing_tests, differentials, True, review_reasons
            )

    # ------------------------------------------------------------------
    # Fallback: Insufficient / missing evidence -> stop safely (UC-12)
    # ------------------------------------------------------------------
    if vwf_ag is None or vwf_ag.status != "OBSERVED":
        missing_tests.append("VWF:Ag")
    if vwf_act is None or vwf_act.status != "OBSERVED":
        missing_tests.append("VWF_PLATELET_DEPENDENT_ACTIVITY")
    if hmwm == "MISSING":
        missing_tests.append("VWF_MULTIMER_ANALYSIS")
    if thrombocytopenia and not ld_ripa_enhanced:
        missing_tests.append("LD_RIPA_AND_TARGETED_2B_GENETICS")
        differentials.append("If 2B suspected, exclude GP1BA platelet-type VWD")

    review_reasons.append("Insufficient lab/clinical evidence for definitive 2021 guideline subtyping")
    label: SubtypeLabel = "UNCLASSIFIED" if (case.author_final_subtype and "unclass" in case.author_final_subtype.lower()) else "NEEDS_REVIEW"
    conf: SubtypeConfidence = "UNCLASSIFIED" if label == "UNCLASSIFIED" else "NEEDS_REVIEW"
    return _build_card(
        case, label, conf, recs, findings,
        missing_tests, differentials, True, review_reasons
    )


def _build_card(
    case: CaseFamilyRecord,
    label: SubtypeLabel,
    confidence: SubtypeConfidence,
    recs: list[str],
    findings: list[str],
    missing_tests: list[str],
    differentials: list[str],
    human_review_required: bool,
    review_reasons: list[str],
) -> CaseSubtypeCard06B:
    return CaseSubtypeCard06B(
        case_uid=case.case_uid,
        cohort_id=case.cohort_id,
        allele_keys=list(case.allele_keys),
        zygosity=case.zygosity,
        phase=case.phase,
        lab_phenotype=case.lab_phenotype,
        author_final_subtype=case.author_final_subtype,
        agent_candidate_subtype=label,
        confidence=confidence,
        matched_guideline_recs=list(dict.fromkeys(recs)),
        supporting_findings=list(dict.fromkeys(findings)),
        missing_tests=list(dict.fromkeys(missing_tests)),
        differential_notes=list(dict.fromkeys(differentials)),
        human_review_required=human_review_required,
        human_review_reasons=list(dict.fromkeys(review_reasons)),
        source_pmid=case.source_pmid,
        source_locator=case.source_locator,
        attachment_access_status=case.attachment_access_status,
    )
