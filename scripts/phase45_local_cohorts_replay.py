#!/usr/bin/env python3
"""Replay local PDF case evidence against a cached Phase 4.4.1 assessment."""

from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from vwf_agent.adapters.local_cohorts import (
    group_overlapping_cases,
    load_local_cohort_dataset,
    match_cases_for_allele,
)
from vwf_agent.reporter import build_review_conflict_log
from vwf_agent.rules_06b import evaluate_06b
from vwf_agent.schemas import (
    CaseFamilyRecord,
    CaseSubtypeCard06B,
    NormalizedAllele,
    PathogenicityCard06A,
    ReviewConflictLogEntry,
    RunManifest,
)
from vwf_agent.store import sha256_bytes, sha256_file

DEFAULT_SOURCE = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase44_1_fixed"
DEFAULT_OUTPUT = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase45_local_cohorts"
RUN_ID = "pilot-exon28-e2e-live50-v2-phase45-local-cohorts"
LOCAL_COHORTS = {"BRNO-VWD", "Heart_of_Europe"}
SOURCE_FILES = (
    "e2e_audit_summary.json", "receipts.json", "variant_evidence_cards.json",
    "case_family_evidence_table.json", "review_conflict_log.json",
    "manifest.json", "pilot_summary_report.json",
)


def _write_json(path: Path, payload: object) -> None:
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _source_protein_conflict(allele: NormalizedAllele, case: CaseFamilyRecord) -> str | None:
    """Compare an explicitly paired BRNO cDNA and protein label to the pilot."""
    for row in case.source_rows:
        pairs = re.findall(
            r"\bp\.\s*([A-Za-z]{3}\d+[A-Za-z]{3})\s*/\s*"
            r"(c\.\s*\d+\s*[ACGT]\s*>\s*[ACGT])",
            row.get("hgvs", ""),
        )
        for protein, coding in pairs:
            if (
                re.sub(r"\s+", "", coding) == allele.canonical_hgvs_c
                and allele.canonical_hgvs_p
                and f"p.{protein}".casefold() != allele.canonical_hgvs_p.casefold()
            ):
                return (
                    f"{row['locator']}:PILOT_SOURCE_PROTEIN_CONFLICT:"
                    f"{allele.canonical_hgvs_c} is reported as p.{protein}; "
                    f"pilot annotation is {allele.canonical_hgvs_p}"
                )
    return None


def _evaluate_local_group(
    group: list[CaseFamilyRecord],
    warnings: list[str],
) -> tuple[CaseSubtypeCard06B, list[dict]]:
    source_cards = [evaluate_06b(case) for case in group]
    # Keep the later, dual-phenotype/dual-multimer source as the representative
    # for counting. Its AI candidate is calculated from its own measurements.
    # Every source-specific case and candidate is retained for expert review.
    index = min(
        range(len(group)),
        key=lambda i: (group[i].cohort_id != "Heart_of_Europe", group[i].case_uid),
    )
    card = source_cards[index].model_copy(deep=True)
    card.local_cohort_records = group
    card.cross_paper_overlap_ids = [case.case_uid for case in group if case.case_uid != card.case_uid]
    reasons = [
        warning for warning in warnings
        if any(warning.startswith(case.source_locator + ":") for case in group)
    ]
    if card.cross_paper_overlap_ids:
        reasons.append(
            "SUSPECTED_CROSS_PAPER_OVERLAP: "
            + ", ".join(case.case_uid for case in group)
            + "; count this connected group once pending identity review"
        )
        if len({source.agent_candidate_subtype for source in source_cards}) > 1:
            reasons.append("CROSS_PAPER_SUBTYPE_CANDIDATE_DISAGREEMENT")
    if reasons:
        card.human_review_required = True
        card.human_review_reasons = list(dict.fromkeys([*card.human_review_reasons, *reasons]))
    return card, [source.model_dump(mode="json") for source in source_cards]


def _adopted_metrics(cards: list[PathogenicityCard06A]) -> dict:
    return {
        "adopted_evidence_count": sum(len(card.adopted_evidence) for card in cards),
        "excluded_evidence_count": sum(len(card.excluded_evidence) for card in cards),
        "candidate_upgrade_count": sum(card.candidate_class in {"P", "LP"} for card in cards),
        "candidate_class_counts": dict(Counter(card.candidate_class for card in cards)),
        "tavtigian_points_by_card": {card.card_id: card.tavtigian_points for card in cards},
    }


def replay_local_cohorts(source_dir: Path, cohorts_dir: Path, output_dir: Path) -> dict:
    """Re-evaluate local case records with the frozen rules and reuse cached 06A."""
    source_dir = source_dir.resolve()
    output_dir = output_dir.resolve()
    if output_dir == source_dir or source_dir in output_dir.parents or output_dir in source_dir.parents:
        raise ValueError("Phase 4.5 output must be separate from the cache baseline")
    if output_dir.exists():
        raise FileExistsError(f"Phase 4.5 output already exists: {output_dir}")

    source_bytes = {name: (source_dir / name).read_bytes() for name in SOURCE_FILES}
    old = {name: json.loads(content) for name, content in source_bytes.items()}
    baseline = old["e2e_audit_summary.json"]
    variants = old["variant_evidence_cards.json"]
    variant_cards = [PathogenicityCard06A.model_validate(card) for card in variants]
    old_cases = old["case_family_evidence_table.json"]
    old_review = old["review_conflict_log.json"]
    for case in old_cases:
        CaseSubtypeCard06B.model_validate(case)
    for review in old_review:
        ReviewConflictLogEntry.model_validate(review)

    alleles = [
        NormalizedAllele(
            allele_key=row["allele_key"],
            canonical_hgvs_c=row["canonical_hgvs_c"],
            canonical_hgvs_p=row.get("canonical_hgvs_p"),
        )
        for row in baseline["variants"]
    ]
    if len({allele.allele_key for allele in alleles}) != len(alleles):
        raise ValueError("Cached pilot allele IDs must be unique")
    if {allele.allele_key for allele in alleles} != {card.allele_key for card in variant_cards}:
        raise ValueError("Cached allele audit and variant cards disagree")

    dataset = load_local_cohort_dataset(cohorts_dir)
    matched = {allele.allele_key: match_cases_for_allele(allele, dataset.cases) for allele in alleles}
    matches_by_id: dict[str, set[str]] = {}
    for allele in alleles:
        for case in matched[allele.allele_key]:
            matches_by_id.setdefault(case.case_uid, set()).add(allele.allele_key)
            conflict = _source_protein_conflict(allele, case)
            if conflict and conflict not in dataset.parsing_warnings:
                dataset.parsing_warnings.append(conflict)

    groups = group_overlapping_cases(dataset.cases)
    pilot_groups = [
        group for group in groups
        if any(case.case_uid in matches_by_id for case in group)
    ]
    local_cards = []
    local_evaluations = {}
    representative_by_id = {}
    for group in pilot_groups:
        card, evaluations = _evaluate_local_group(group, dataset.parsing_warnings)
        local_cards.append(card)
        local_evaluations[card.case_uid] = evaluations
        for case in group:
            representative_by_id[case.case_uid] = card

    # A cached extraction from the same paper may describe a patient already
    # represented by the source table. Without a distinct patient identity,
    # retain it for review and withhold it from independent case counting.
    old_local = [case for case in old_cases if case["cohort_id"] in LOCAL_COHORTS]
    retained = []
    held_cached_cases = []
    for cached_case in old_cases:
        if cached_case["cohort_id"] in LOCAL_COHORTS:
            continue
        source_alleles = set(cached_case["allele_keys"])
        potential_sources = [
            case for case in dataset.cases
            if case.source_pmid == cached_case["source_pmid"]
            and matches_by_id.get(case.case_uid, set()) & source_alleles
        ]
        if not potential_sources:
            retained.append(cached_case)
            continue
        source_ids = [case.case_uid for case in potential_sources]
        reason = (
            f"SAME_PAPER_CACHED_CASE_IDENTITY_UNCONFIRMED: {cached_case['case_uid']} "
            f"may refer to {', '.join(source_ids)}"
        )
        held_cached_cases.append({
            "cached_card": cached_case,
            "potential_source_case_ids": source_ids,
            "reason": reason,
        })
        for case in potential_sources:
            card = representative_by_id[case.case_uid]
            card.human_review_required = True
            if reason not in card.human_review_reasons:
                card.human_review_reasons.append(reason)

    replaced_ids = {
        case["case_uid"] for case in old_local
    } | {
        entry["cached_card"]["case_uid"] for entry in held_cached_cases
    }
    if any(case.get("expert_signoff", {}).get("signed_off") for case in old_cases if case["case_uid"] in replaced_ids):
        raise ValueError("Local cohort replay requires explicit review of existing signed case assessments")

    superseded_reviews = [
        entry for entry in old_review
        if entry["target_type"] == "CASE_06B" and entry["target_id"] in replaced_ids
    ]
    if any(entry.get("final_signed_conclusion") for entry in superseded_reviews):
        raise ValueError("Local cohort replay cannot replace signed case conflict entries")
    review_log = [entry for entry in old_review if entry not in superseded_reviews]
    for index, entry in enumerate(build_review_conflict_log([], local_cards), 1):
        entry.entry_id = f"PHASE45-REV-{index:04d}"
        review_log.append(entry.model_dump(mode="json"))

    cards = [*retained, *(card.model_dump(mode="json") for card in local_cards)]
    if len({card["case_uid"] for card in cards}) != len(cards):
        raise ValueError("Duplicate counted case ID after local cohort replay")

    matched_variant_rows = [
        {
            "allele_key": allele.allele_key,
            "canonical_hgvs_c": allele.canonical_hgvs_c,
            "source_case_ids": [case.case_uid for case in matched[allele.allele_key]],
            "independent_case_ids": sorted({
                representative_by_id[case.case_uid].case_uid for case in matched[allele.allele_key]
            }),
        }
        for allele in alleles if matched[allele.allele_key]
    ]
    for pdf_name, pmid in (
        ("BRNO_AppendixA_2019.pdf", "30722078"),
        ("HeartOfEurope_TableS1_2022.pdf", "36299619"),
    ):
        if pdf_name not in dataset.pdf_stats:
            continue
        stats = dataset.pdf_stats[pdf_name]
        source_cases = [case for case in dataset.cases if case.source_pmid == pmid]
        hits = [case for case in source_cases if case.case_uid in matches_by_id]
        stats.update({
            "source_pmid": pmid,
            "sha256": sha256_file(cohorts_dir / pdf_name),
            "matched_patient_count": len(hits),
            "matched_physical_row_count": sum(len(case.source_rows) for case in hits),
            "matched_family_count": len({case.family_id for case in hits if case.family_id}),
            "matched_variants": [
                allele.canonical_hgvs_c for allele in alleles
                if any(case.source_pmid == pmid for case in matched[allele.allele_key])
            ],
            "missing_source_columns": ["lab_phenotype", "Hydragel"] if pmid == "30722078" else [],
        })

    old_by_id = {case["case_uid"]: case for case in old_local}
    new_by_id = {card.case_uid: card for card in local_cards}
    tracked_fields = (
        "zygosity", "lab_phenotype", "author_final_subtype", "agent_candidate_subtype",
        "confidence", "human_review_required", "human_review_reasons", "source_locator",
    )
    changes = []
    for uid in sorted(old_by_id.keys() & new_by_id.keys()):
        before, after = old_by_id[uid], new_by_id[uid].model_dump(mode="json")
        changed = {
            field: {"before": before[field], "after": after[field]}
            for field in tracked_fields if before[field] != after[field]
        }
        if changed:
            changes.append({"case_uid": uid, "changes": changed})

    hashes = {name: sha256_bytes(content) for name, content in source_bytes.items()}
    metrics = _adopted_metrics(variant_cards)
    audit = {
        "run_id": RUN_ID,
        "source_run_id": baseline["run_id"],
        "source_directory": str(source_dir),
        "source_file_sha256": hashes,
        "llm_calls": 0,
        "source_http_calls": 0,
        "pdfs": dataset.pdf_stats,
        "physical_row_count": sum(stats["physical_row_count"] for stats in dataset.pdf_stats.values()),
        "unique_source_patient_count": len(dataset.cases),
        "cross_paper_overlap_count": len(dataset.overlaps),
        "cross_paper_overlaps": dataset.overlaps,
        "cross_paper_overlap_groups": [
            [case.case_uid for case in group] for group in groups if len(group) > 1
        ],
        "independent_case_count_all_local_cohorts": len(groups),
        "matched_source_patient_count": len(matches_by_id),
        "matched_independent_case_count": len(pilot_groups),
        "matched_pilot_variant_count": len(matched_variant_rows),
        "matched_pilot_variants": matched_variant_rows,
        "matched_cross_paper_overlap_group_count": sum(len(group) > 1 for group in pilot_groups),
        "parsing_warning_count": len(dataset.parsing_warnings),
        "parsing_warnings": dataset.parsing_warnings,
        "source_patient_records": [case.model_dump(mode="json") for case in dataset.cases],
        "matched_source_case_evaluations": local_evaluations,
        "cached_same_paper_cases_held_for_identity_review": held_cached_cases,
        "superseded_local_review_entries": superseded_reviews,
        "case_evidence_comparison": {
            "local_case_count_before": len(old_local),
            "local_case_count_after": len(local_cards),
            "local_case_ids_added": sorted(new_by_id.keys() - old_by_id.keys()),
            "local_case_ids_removed": sorted(old_by_id.keys() - new_by_id.keys()),
            "changed_local_cards": changes,
            "case_family_row_count_before": len(old_cases),
            "case_family_row_count_after": len(cards),
            "cached_other_case_count_reused": len(retained),
            "cached_same_paper_case_count_held": len(held_cached_cases),
        },
        "variant_evidence_comparison": {
            "before": metrics, "after": metrics, "identical_cached_variant_cards": True,
            "adopted_evidence_count_delta": 0, "candidate_upgrade_count_delta": 0,
        },
    }
    summaries_by_key = {row["allele_key"]: row for row in matched_variant_rows}
    summary = {
        "run_id": RUN_ID,
        "execution_mode": "offline_local_cohort_cache_replay",
        "source_run_id": baseline["run_id"],
        "llm_calls": 0,
        "new_llm_calls": 0,
        "source_http_calls": 0,
        "selected_allele_count": len(alleles),
        "local_case_count": len(local_cards),
        "local_cross_paper_overlap_count": len(dataset.overlaps),
        "case_family_row_count": len(cards),
        "candidate_upgrade_count": metrics["candidate_upgrade_count"],
        "adopted_evidence_count_before": metrics["adopted_evidence_count"],
        "adopted_evidence_count_after": metrics["adopted_evidence_count"],
        "adopted_evidence_count_delta": 0,
        "candidate_upgrade_count_delta": 0,
        "predictor_slice_status": baseline.get("predictor_slice_status"),
        "predictor_slice_path": baseline.get("predictor_slice_path"),
        "cached_baseline_complete_extraction_count": baseline.get("reused_baseline_complete_extraction_count"),
        "cached_phase44_slice_terminal_counts": baseline.get("phase44_slice_terminal_counts"),
        "historical_receipt_status_counts": dict(Counter(r["status"] for r in old["receipts.json"])),
        "historical_receipt_count": len(old["receipts.json"]),
        "cohort_overlaps": dataset.overlaps,
        "warnings": dataset.parsing_warnings,
        "local_cohorts_audit": "local_cohorts_audit.json",
        "variants": [
            {
                **row,
                "literature_mode": "cached",
                "llm_execute_requested": False,
                "local_matched_case_count": len(
                    summaries_by_key.get(row["allele_key"], {}).get("independent_case_ids", [])
                ),
            }
            for row in baseline["variants"]
        ],
    }
    old_manifest = old["manifest.json"]
    manifest_data = {
        key: value for key, value in old_manifest.items() if key in RunManifest.model_fields
    }
    manifest_data.update({
        "run_id": RUN_ID,
        "execution_mode": "deterministic",
        "generated_at_iso": datetime.now(timezone.utc).isoformat(),
        "input_file_hashes": {
            **old_manifest.get("input_file_hashes", {}),
            **{name: stats["sha256"] for name, stats in dataset.pdf_stats.items()},
            **{f"cached_baseline/{name}": digest for name, digest in hashes.items()},
        },
        "n_alleles": len(alleles),
        "n_cases": len(cards),
        "n_06a_cards": len(variant_cards),
        "n_06b_cards": len(cards),
    })
    manifest = RunManifest.model_validate(manifest_data)
    report = dict(old["pilot_summary_report.json"])
    undetermined = sum(card["agent_candidate_subtype"] in {"NEEDS_REVIEW", "UNCLASSIFIED"} for card in cards)
    report.update({
        "run_id": RUN_ID,
        "traceable_case_evidence_count": sum(bool(card.get("source_locator")) for card in cards),
        "unclassified_or_needs_review_06b_count": undetermined,
        "undetermined_06b_count": undetermined,
    })

    # Validate and finish the replay before creating a new destination.
    output_dir.mkdir(parents=True, exist_ok=False)
    for name in ("receipts.json", "variant_evidence_cards.json"):
        (output_dir / name).write_bytes(source_bytes[name])
    for name, payload in (
        ("e2e_audit_summary.json", summary),
        ("case_family_evidence_table.json", cards),
        ("review_conflict_log.json", review_log),
        ("manifest.json", manifest.model_dump(mode="json")),
        ("pilot_summary_report.json", report),
        ("local_cohorts_audit.json", audit),
    ):
        _write_json(output_dir / name, payload)
    return audit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--cohorts-dir", type=Path, default=PROJECT_ROOT / "data/cohorts")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    audit = replay_local_cohorts(args.source_dir, args.cohorts_dir, args.output_dir)
    print(json.dumps({
        key: audit[key] for key in (
            "physical_row_count", "unique_source_patient_count", "cross_paper_overlap_count",
            "matched_independent_case_count", "matched_pilot_variant_count", "parsing_warning_count",
            "llm_calls", "source_http_calls",
        )
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
