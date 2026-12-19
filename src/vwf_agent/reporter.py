"""Deliverable exporter for the 4 Excel-specified outputs + Manifest & Receipts.

Deliverables (per Excel '交付与专家复核'):
1. variant_evidence_cards.json / .csv
2. case_family_evidence_table.json / .csv
3. review_conflict_log.json
4. pilot_summary_report.json / .md
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from .schemas import (
    CaseSubtypeCard06B,
    NormalizedAllele,
    PathogenicityCard06A,
    PilotSummaryReport,
    ReviewConflictLogEntry,
    RunManifest,
    TechnicalCallReceipt,
)
from .store import utc_now_iso


def build_review_conflict_log(
    cards_06a: list[PathogenicityCard06A],
    cards_06b: list[CaseSubtypeCard06B],
) -> list[ReviewConflictLogEntry]:
    """Generate Delivery #3 entries for all items requiring expert review or arbitration."""
    entries: list[ReviewConflictLogEntry] = []
    now = utc_now_iso()
    seq = 1
    for c in cards_06a:
        if c.human_review_required or c.conflicts:
            entries.append(
                ReviewConflictLogEntry(
                    entry_id=f"REV-{seq:04d}",
                    target_type="VARIANT_06A",
                    target_id=c.card_id,
                    conflict_categories=list(dict.fromkeys([*c.conflicts, *c.human_review_reasons])),
                    agent_candidate=f"{c.candidate_class} ({c.status}; {c.combination_path})",
                    missing_evidence=list(c.missing_evidence),
                    rule_version=f"{c.rule_set_id}:{c.rule_version}",
                    created_at_iso=now,
                )
            )
            seq += 1
    for b in cards_06b:
        if b.human_review_required:
            entries.append(
                ReviewConflictLogEntry(
                    entry_id=f"REV-{seq:04d}",
                    target_type="CASE_06B",
                    target_id=b.case_uid,
                    conflict_categories=list(dict.fromkeys(b.human_review_reasons)),
                    agent_candidate=f"{b.agent_candidate_subtype} ({b.confidence})",
                    missing_evidence=list(b.missing_tests),
                    rule_version="ASH_ISTH_NHF_WFH_2021",
                    created_at_iso=now,
                )
            )
            seq += 1
    return entries


def build_pilot_summary(
    *,
    run_id: str,
    alleles: list[NormalizedAllele],
    cards_06a: list[PathogenicityCard06A],
    cards_06b: list[CaseSubtypeCard06B],
) -> PilotSummaryReport:
    """Compute Delivery #4 metrics strictly separating DB labels, traceable cases, & sign-off."""
    baseline_vus = sum(
        1 for a in alleles if (a.clinvar_classification or "").lower() == "uncertain significance"
    )
    cand_plp = sum(1 for c in cards_06a if c.candidate_class in {"P", "LP"})
    signed_plp = sum(
        1
        for c in cards_06a
        if c.expert_signoff.signed_off and c.expert_signoff.final_conclusion in {"P", "LP"}
    )
    signed_vus = sum(
        1
        for c in cards_06a
        if c.status == "RETAINED_VUS"
        or (c.expert_signoff.signed_off and c.expert_signoff.final_conclusion == "VUS")
    )
    signed_blb = sum(
        1
        for c in cards_06a
        if c.expert_signoff.signed_off and c.expert_signoff.final_conclusion in {"B", "LB"}
    )
    pending_06a = sum(1 for c in cards_06a if c.status == "REASSESSMENT_PENDING")
    review_06a = sum(1 for c in cards_06a if c.human_review_required)

    new_db_subtype = sum(
        1
        for a in alleles
        if a.hgmd_disease and (not a.clinvar_conditions or "not provided" in a.clinvar_conditions.lower())
    )
    traceable_cases = sum(1 for b in cards_06b if bool(b.source_locator))
    expert_confirmed_subtypes = sum(
        1
        for b in cards_06b
        if b.expert_signoff.signed_off and b.expert_signoff.final_conclusion is not None
    )
    unclass_06b = sum(
        1 for b in cards_06b if b.agent_candidate_subtype in {"UNCLASSIFIED", "NEEDS_REVIEW"}
    )

    false_upgrades = sum(
        1
        for c in cards_06a
        if c.candidate_class in {"P", "LP"}
        and c.expert_signoff.signed_off
        and c.expert_signoff.final_conclusion not in {"P", "LP"}
    )
    false_subtypes = sum(
        1
        for b in cards_06b
        if b.confidence == "CONFIRMED_CANDIDATE"
        and b.expert_signoff.signed_off
        and b.expert_signoff.final_conclusion is not None
        and b.expert_signoff.final_conclusion != b.agent_candidate_subtype
    )

    return PilotSummaryReport(
        run_id=run_id,
        baseline_vus_denominator=baseline_vus,
        candidate_upgraded_p_lp=cand_plp,
        expert_signed_upgraded_p_lp=signed_plp,
        expert_signed_retained_vus=signed_vus,
        expert_signed_b_lb=signed_blb,
        reassessment_pending_count=pending_06a,
        needs_human_review_06a_count=review_06a,
        new_db_subtype_label_count=new_db_subtype,
        traceable_case_evidence_count=traceable_cases,
        expert_confirmed_subtype_count=expert_confirmed_subtypes,
        unclassified_or_needs_review_06b_count=unclass_06b,
        false_upgrade_count=false_upgrades,
        false_subtyping_count=false_subtypes,
        undetermined_06a_count=pending_06a,
        undetermined_06b_count=unclass_06b,
        vwfp1_flagged_allele_count=sum(1 for a in alleles if a.in_vwfp1_homologous_region),
    )


def export_deliverables(
    *,
    output_dir: Path,
    manifest: RunManifest,
    alleles: list[NormalizedAllele],
    cards_06a: list[PathogenicityCard06A],
    cards_06b: list[CaseSubtypeCard06B],
    receipts: list[TechnicalCallReceipt],
) -> dict[str, Path]:
    """Write all 4 deliverables plus manifest and call receipts."""
    output_dir.mkdir(parents=True, exist_ok=True)
    review_log = build_review_conflict_log(cards_06a, cards_06b)
    summary = build_pilot_summary(
        run_id=manifest.run_id,
        alleles=alleles,
        cards_06a=cards_06a,
        cards_06b=cards_06b,
    )

    paths: dict[str, Path] = {}

    def write_json(name: str, obj: Any) -> Path:
        p = output_dir / name
        p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")
        paths[name] = p
        return p

    write_json("manifest.json", manifest.model_dump())
    write_json("receipts.json", [r.model_dump() for r in receipts])
    write_json("variant_evidence_cards.json", [c.model_dump() for c in cards_06a])
    write_json("case_family_evidence_table.json", [b.model_dump() for b in cards_06b])
    write_json("review_conflict_log.json", [e.model_dump() for e in review_log])
    write_json("pilot_summary_report.json", summary.model_dump())

    # CSV exports for clinical review in Excel
    csv_06a = output_dir / "variant_evidence_cards.csv"
    with csv_06a.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.writer(f)
        writer.writerow([
            "card_id", "allele_key", "disease_subtype", "inheritance_mode",
            "rule_set_id", "baseline_clinvar_class", "baseline_hgmd_tag",
            "adopted_codes", "excluded_codes", "combination_path",
            "candidate_class", "status", "tavtigian_points", "tavtigian_auxiliary_class",
            "conflicts", "missing_evidence", "human_review_required", "expert_final_conclusion",
        ])
        for c in cards_06a:
            writer.writerow([
                c.card_id, c.allele_key, c.disease_subtype, c.inheritance_mode,
                c.rule_set_id, c.baseline_clinvar_class or "", c.baseline_hgmd_tag or "",
                "; ".join(f"{e.code}({e.strength})" for e in c.adopted_evidence),
                "; ".join(f"{e.code}:{e.exclusion_reason}" for e in c.excluded_evidence),
                c.combination_path, c.candidate_class, c.status,
                "" if c.tavtigian_points is None else c.tavtigian_points,
                c.tavtigian_auxiliary_class or "",
                " | ".join(c.conflicts),
                " | ".join(c.missing_evidence),
                c.human_review_required,
                c.expert_signoff.final_conclusion or "",
            ])
    paths["variant_evidence_cards.csv"] = csv_06a

    csv_06b = output_dir / "case_family_evidence_table.csv"
    with csv_06b.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.writer(f)
        writer.writerow([
            "case_uid", "cohort_id", "allele_keys", "zygosity", "phase",
            "lab_phenotype", "author_final_subtype",
            "agent_candidate_subtype", "confidence", "matched_guideline_recs",
            "missing_tests", "differential_notes", "human_review_required",
            "expert_final_conclusion", "source_pmid", "source_locator", "attachment_access_status",
        ])
        for b in cards_06b:
            writer.writerow([
                b.case_uid, b.cohort_id, "; ".join(b.allele_keys), b.zygosity, b.phase,
                b.lab_phenotype or "", b.author_final_subtype or "",
                b.agent_candidate_subtype, b.confidence,
                "; ".join(b.matched_guideline_recs),
                "; ".join(b.missing_tests),
                " | ".join(b.differential_notes),
                b.human_review_required,
                b.expert_signoff.final_conclusion or "",
                b.source_pmid or "", b.source_locator, b.attachment_access_status,
            ])
    paths["case_family_evidence_table.csv"] = csv_06b

    # Markdown pilot summary
    md_path = output_dir / "pilot_summary_report.md"
    md_lines = [
        f"# VWF/VWD Variant & Subtyping Pilot Report (`{manifest.run_id}`)",
        "",
        f"- **Generated (UTC)**: `{manifest.generated_at_iso}`",
        f"- **Execution Mode**: `{manifest.execution_mode}`",
        f"- **Baseline ClinVar VUS Denominator**: {summary.baseline_vus_denominator}",
        f"- **VWFP1 Homologous-Region Flagged Alleles**: {summary.vwfp1_flagged_allele_count}",
        "",
        "## 06A Variant Pathogenicity Reassessment",
        f"- Candidate P/LP (pre-sign-off): **{summary.candidate_upgraded_p_lp}**",
        f"- Expert Signed-Off P/LP (counts toward upgrade rate): **{summary.expert_signed_upgraded_p_lp}**",
        f"- Expert Signed-Off Retained VUS: **{summary.expert_signed_retained_vus}**",
        f"- Reassessment Pending (distinct from Retained VUS): **{summary.reassessment_pending_count}**",
        f"- Flagged for Human Review: **{summary.needs_human_review_06a_count}**",
        f"- False Upgrades (post-sign-off): **{summary.false_upgrade_count}**",
        "",
        "## 06B Case Subtyping & Coverage",
        f"- Newly Added Database Subtype Labels: **{summary.new_db_subtype_label_count}**",
        f"- Traceable Case-Level Evidence Records: **{summary.traceable_case_evidence_count}**",
        f"- Expert-Confirmed Subtypes: **{summary.expert_confirmed_subtype_count}**",
        f"- Unclassified / Needs Review Cases: **{summary.unclassified_or_needs_review_06b_count}**",
        f"- False Subtyping (post-sign-off): **{summary.false_subtyping_count}**",
    ]
    md_path.write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    paths["pilot_summary_report.md"] = md_path

    return paths
