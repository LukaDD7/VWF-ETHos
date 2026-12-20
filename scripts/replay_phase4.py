#!/usr/bin/env python3
"""Apply the local predictor slice to the frozen Phase 3.3 audit without network access."""

from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from vwf_agent.adapters.predictors import PredictorSliceAdapter, build_predictor_evidence_items
from vwf_agent.excel_ingest import load_clinvar_hgmd_merge
from vwf_agent.reporter import export_deliverables
from vwf_agent.rules_06a import evaluate_06a
from vwf_agent.schemas import (
    CaseSubtypeCard06B,
    PathogenicityCard06A,
    PopulationFrequency,
    RunManifest,
    TechnicalCallReceipt,
)

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SOURCE = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_gate_replay_retry2"
OUTPUT = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase4_replay"
PREDICTORS = PROJECT_ROOT / "data/predictors/vwf_exon28_pilot50_predictors.tsv"


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _export_card_csv(path: Path, cards: list[PathogenicityCard06A]) -> None:
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "card_id", "allele_key", "disease_subtype", "inheritance_mode", "rule_set_id",
            "baseline_clinvar_class", "baseline_hgmd_tag", "adopted_codes", "excluded_codes",
            "combination_path", "candidate_class", "status", "tavtigian_points",
            "tavtigian_auxiliary_class", "conflicts", "missing_evidence", "human_review_required",
            "expert_final_conclusion",
        ])
        for card in cards:
            writer.writerow([
                card.card_id,
                card.allele_key,
                card.disease_subtype,
                card.inheritance_mode,
                card.rule_set_id,
                card.baseline_clinvar_class or "",
                card.baseline_hgmd_tag or "",
                "; ".join(f"{item.code}({item.strength})" for item in card.adopted_evidence),
                "; ".join(f"{item.code}:{item.exclusion_reason}" for item in card.excluded_evidence),
                card.combination_path,
                card.candidate_class,
                card.status,
                "" if card.tavtigian_points is None else card.tavtigian_points,
                card.tavtigian_auxiliary_class or "",
                " | ".join(card.conflicts),
                " | ".join(card.missing_evidence),
                card.human_review_required,
                card.expert_signoff.final_conclusion or "",
            ])


def _card_map(cards: list[PathogenicityCard06A]) -> dict[str, PathogenicityCard06A]:
    return {card.allele_key: card for card in cards}


def _gate_exclusions(cards: list[PathogenicityCard06A]) -> dict[str, list[tuple[str, str, str | None]]]:
    gates: dict[str, list[tuple[str, str, str | None]]] = {}
    for card in cards:
        gates[card.allele_key] = sorted(
            (item.evidence_id, item.code, item.exclusion_reason)
            for item in card.excluded_evidence
            if not item.is_database_label_only and item.source_type != "PREDICTOR"
        )
    return gates


def _status_counts(receipts: list[dict[str, Any]]) -> tuple[dict[str, int], dict[str, int]]:
    final = Counter(
        receipt["status"]
        for receipt in receipts
        if receipt["stage"] == "EXTRACT_STRUCTURED_EVIDENCE"
        and ":retry2:connection-retry" not in receipt["call_key"]
    )
    overall = Counter(receipt["status"] for receipt in receipts)
    statuses = ("COMPLETE", "DRY_RUN", "SKIPPED_NO_INPUT", "TECHNICAL_UNSCORED", "SCHEMA_REJECTED", "QUOTA_BLOCKED")
    return (
        {status: final.get(status, 0) for status in statuses if final.get(status, 0)},
        {status: overall.get(status, 0) for status in statuses},
    )


def replay() -> dict[str, Any]:
    if not SOURCE.is_dir():
        raise FileNotFoundError(SOURCE)
    if not PREDICTORS.is_file():
        raise FileNotFoundError(PREDICTORS)
    if not OUTPUT.is_dir() or not (OUTPUT / "epmc_coverage_diagnosis.json").is_file():
        raise ValueError("Run the Europe PMC coverage diagnosis into a fresh Phase 4 output first")
    replay_files = {
        "case_family_evidence_table.csv",
        "case_family_evidence_table.json",
        "e2e_audit_summary.json",
        "manifest.json",
        "pilot_summary_report.json",
        "pilot_summary_report.md",
        "receipts.json",
        "review_conflict_log.json",
        "state.sqlite3",
        "variant_evidence_cards.csv",
        "variant_evidence_cards.json",
    }
    unexpected = set(path.name for path in OUTPUT.iterdir()) - replay_files - {"epmc_coverage_diagnosis.json"}
    if unexpected:
        raise FileExistsError(f"Phase 4 output already contains replay files: {sorted(unexpected)}")

    source_summary = _load(SOURCE / "e2e_audit_summary.json")
    predictor_metadata = _load(PROJECT_ROOT / "data/predictors/vwf_exon28_pilot50_predictors.meta.json")
    source_cards = [PathogenicityCard06A.model_validate(value) for value in _load(SOURCE / "variant_evidence_cards.json")]
    source_by_allele = _card_map(source_cards)
    variants = source_summary["variants"]
    if len(variants) != 50 or set(source_by_allele) != {row["allele_key"] for row in variants}:
        raise ValueError("Retry2 cache must contain the audited 50-variant cohort")
    alleles = {allele.allele_key: allele for allele in load_clinvar_hgmd_merge(PROJECT_ROOT / "data/raw" / source_summary["input_excel"])}
    predictor_adapter = PredictorSliceAdapter(PREDICTORS)

    cards_after: list[PathogenicityCard06A] = []
    variant_audit: list[dict[str, Any]] = []
    for row in variants:
        allele_key = row["allele_key"]
        old_card = source_by_allele[allele_key]
        coordinates = row["clinvar_grch38_coordinates"]
        if not all(coordinates.get(field) is not None for field in ("chrom", "pos", "ref", "alt")):
            raise ValueError(f"Replay row has no validated GRCh38 allele key: {row['canonical_hgvs_c']}")
        allele = alleles[allele_key].model_copy(update={
            "grch38_chrom": str(coordinates["chrom"]),
            "grch38_pos": int(coordinates["pos"]),
            "grch38_ref": str(coordinates["ref"]),
            "grch38_alt": str(coordinates["alt"]),
            "population_freq": PopulationFrequency.model_validate(row["population_frequency"]),
        })
        scores = predictor_adapter.lookup(allele)
        predictor_items = build_predictor_evidence_items(allele, scores, rule_set_id=old_card.rule_set_id)
        baseline_replay = evaluate_06a(
            allele=allele,
            disease_subtype=old_card.disease_subtype,
            inheritance_mode=old_card.inheritance_mode,
            evidence_items=list(old_card.adopted_evidence),
        )
        if (
            baseline_replay.tavtigian_points != old_card.tavtigian_points
            or baseline_replay.candidate_class != old_card.candidate_class
            or baseline_replay.combination_path != old_card.combination_path
        ):
            raise AssertionError(f"Zero-predictor baseline failed to reproduce for {row['canonical_hgvs_c']}")
        evaluated = evaluate_06a(
            allele=allele,
            disease_subtype=old_card.disease_subtype,
            inheritance_mode=old_card.inheritance_mode,
            evidence_items=[*old_card.adopted_evidence, *predictor_items],
        )
        nonpredictor_exclusions = [item for item in old_card.excluded_evidence if item.source_type != "PREDICTOR"]
        excluded = [*nonpredictor_exclusions, *evaluated.excluded_evidence]
        after = evaluated.model_copy(update={
            "card_id": old_card.card_id,
            "baseline_clinvar_class": old_card.baseline_clinvar_class,
            "baseline_hgmd_tag": old_card.baseline_hgmd_tag,
            "excluded_evidence": excluded,
            "human_review_required": old_card.human_review_required or evaluated.human_review_required,
            "human_review_reasons": list(dict.fromkeys([
                *old_card.human_review_reasons,
                *evaluated.human_review_reasons,
            ])),
            "status": old_card.status if old_card.human_review_required else evaluated.status,
            "expert_signoff": old_card.expert_signoff,
        })
        cards_after.append(after)
        row["predictor_slice_found"] = scores.found
        row["predictor_source_locator"] = scores.source_locator
        row["predictor_scores"] = scores.model_dump()
        row["predictor_evidence_codes"] = [item.code for item in predictor_items]
        variant_audit.append({
            "canonical_hgvs_c": row["canonical_hgvs_c"],
            "allele_key": allele_key,
            "predictor_scores": scores.model_dump(),
            "predictor_evidence_codes": [item.code for item in predictor_items],
            "adopted_predictor_codes": [
                item.code for item in after.adopted_evidence if item.source_type == "PREDICTOR"
            ],
        })

    after_by_allele = _card_map(cards_after)
    base_gates = _gate_exclusions(source_cards)
    after_gates = _gate_exclusions(cards_after)
    if base_gates != after_gates:
        raise AssertionError("Phase 3.3 evidence-gate exclusions changed during predictor replay")
    if sum(
        item.exclusion_reason == "QUOTE_ALLELE_MISMATCH"
        for card in cards_after for item in card.excluded_evidence
    ) != source_summary["quote_allele_mismatch_count_total"]:
        raise AssertionError("Phase 3.3 quote-allele mismatch count changed")
    if sum(
        item.is_unconfirmed_pm3 and item.depends_on_unconfirmed_phase
        for card in cards_after for item in card.excluded_evidence
    ) != source_summary["pm3_unconfirmed_phase_held_count_total"]:
        raise AssertionError("Phase 3.3 unconfirmed PM3 phase hold count changed")

    case_cards = [CaseSubtypeCard06B.model_validate(value) for value in _load(SOURCE / "case_family_evidence_table.json")]
    receipts = _load(SOURCE / "receipts.json")
    manifest = _load(SOURCE / "manifest.json")
    manifest["run_id"] = "pilot-exon28-e2e-live50-v2-phase4-replay"
    manifest["execution_mode"] = "deterministic"
    manifest["generated_at_iso"] = datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")
    manifest["input_file_hashes"] = {
        **manifest.get("input_file_hashes", {}),
        PREDICTORS.name: _sha256(PREDICTORS),
    }
    manifest["n_alleles"] = len(variants)
    manifest["n_cases"] = len(case_cards)
    manifest["n_06a_cards"] = len(cards_after)
    manifest["n_06b_cards"] = len(case_cards)
    exported = export_deliverables(
        output_dir=OUTPUT,
        manifest=RunManifest.model_validate({
            key: value for key, value in manifest.items()
            if key not in {"predictor_slice_status", "predictor_slice_path"}
        }),
        alleles=[alleles[row["allele_key"]] for row in variants],
        cards_06a=cards_after,
        cards_06b=case_cards,
        receipts=[TechnicalCallReceipt.model_validate(value) for value in receipts],
    )
    _export_card_csv(OUTPUT / "variant_evidence_cards.csv", cards_after)

    # Keep every original Phase 3.3 review row, including archived technical receipts and quote/phase holds.
    review = _load(SOURCE / "review_conflict_log.json")
    _write(OUTPUT / "review_conflict_log.json", review)
    _, receipt_status_counts = _status_counts(receipts)
    final_status_counts = source_summary["final_slice_status_counts"]
    before_after = []
    gained_pp3: set[str] = set()
    gained_bp4: set[str] = set()
    point_changes = []
    candidate_changes = []
    for row in variants:
        allele_key = row["allele_key"]
        before = source_by_allele[allele_key]
        after = after_by_allele[allele_key]
        before_codes = {item.code for item in before.adopted_evidence}
        after_codes = {item.code for item in after.adopted_evidence}
        if "PP3_Supporting" not in before_codes and "PP3_Supporting" in after_codes:
            gained_pp3.add(row["canonical_hgvs_c"])
        if "BP4_Supporting" not in before_codes and "BP4_Supporting" in after_codes:
            gained_bp4.add(row["canonical_hgvs_c"])
        if before.tavtigian_points != after.tavtigian_points:
            point_changes.append({
                "canonical_hgvs_c": row["canonical_hgvs_c"],
                "before": before.tavtigian_points,
                "after": after.tavtigian_points,
            })
        if before.candidate_class != after.candidate_class:
            candidate_changes.append({
                "canonical_hgvs_c": row["canonical_hgvs_c"],
                "before": before.candidate_class,
                "after": after.candidate_class,
            })
        before_after.append({
            "canonical_hgvs_c": row["canonical_hgvs_c"],
            "tavtigian_points_before": before.tavtigian_points,
            "tavtigian_points_after": after.tavtigian_points,
            "candidate_class_before": before.candidate_class,
            "candidate_class_after": after.candidate_class,
        })

    summary = dict(source_summary)
    summary.update({
        "run_id": manifest["run_id"],
        "execution_mode": manifest["execution_mode"],
        "predictor_slice_status": "CONFIGURED",
        "predictor_slice_path": str(PREDICTORS.relative_to(PROJECT_ROOT)),
        "source_http_calls": 0,
        "new_llm_calls": 0,
        "external_phase4_http_calls": {
            "epmc_diagnosis": _load(OUTPUT / "epmc_coverage_diagnosis.json")["source_http_calls"],
            "predictor_provider_queries": predictor_metadata["variant_provider_query_count"],
        },
        "candidate_upgrade_count": sum(card.candidate_class in {"P", "LP"} for card in cards_after),
        "final_slice_status_counts": final_status_counts,
        "receipt_status_counts": receipt_status_counts,
        "pp3_supporting_new_variant_count": len(gained_pp3),
        "pp3_supporting_new_variants": sorted(gained_pp3),
        "bp4_supporting_new_variant_count": len(gained_bp4),
        "bp4_supporting_new_variants": sorted(gained_bp4),
        "predictor_slice_coverage": {
            "variant_count": len(variants),
            "lookup_found_count": sum(row["predictor_slice_found"] for row in variants),
            "zero_predictor_baseline_reproduced": True,
            "score_column_non_null_counts": {
                field: sum(row["predictor_scores"][field] is not None for row in variants)
                for field in ("revel", "spliceai_max", "alphamissense", "cadd_phred")
            },
        },
        "phase4_score_comparison": {
            "pp3_supporting_new_variants": sorted(gained_pp3),
            "bp4_supporting_new_variants": sorted(gained_bp4),
            "tavtigian_point_changes": point_changes,
            "candidate_class_changes": candidate_changes,
            "variant_comparison": before_after,
        },
        "phase33_gate_invariants": {
            "existing_non_database_exclusions_identical": True,
            "quote_allele_mismatch_count_total": sum(
                item.exclusion_reason == "QUOTE_ALLELE_MISMATCH"
                for card in cards_after for item in card.excluded_evidence
            ),
            "pm3_unconfirmed_phase_held_count_total": sum(
                item.is_unconfirmed_pm3 and item.depends_on_unconfirmed_phase
                for card in cards_after for item in card.excluded_evidence
            ),
            "focused_variants": {
                row["canonical_hgvs_c"]: [
                    {"evidence_id": item.evidence_id, "code": item.code, "reason": item.exclusion_reason}
                    for item in after_by_allele[row["allele_key"]].excluded_evidence
                    if item.source_type != "PREDICTOR" and not item.is_database_label_only
                ]
                for row in variants
                if row["canonical_hgvs_c"] in {"c.3797C>A", "c.3835G>A", "c.4027A>G", "c.4130C>T", "c.4238C>T"}
            },
        },
        "predictor_variant_audit": variant_audit,
    })
    _write(OUTPUT / "e2e_audit_summary.json", summary)
    _write(OUTPUT / "manifest.json", manifest)
    _write(OUTPUT / "pilot_summary_report.json", _load(exported["pilot_summary_report.json"]))

    diagnosis = _load(OUTPUT / "epmc_coverage_diagnosis.json")
    summary["epmc_diagnosis"] = {
        "unique_pmcid_count": diagnosis["unique_pmcid_count_with_historical_http_unavailable"],
        "pmcid_probe_counts_by_http_status": diagnosis["pmcid_probe_counts_by_http_status"],
        "pmcid_probe_counts_by_classification": diagnosis["pmcid_probe_counts_by_classification"],
        "skipped_no_input_reason_distribution": diagnosis["skipped_no_input_reason_distribution"]["counts"],
    }
    _write(OUTPUT / "e2e_audit_summary.json", summary)
    return summary


if __name__ == "__main__":
    result = replay()
    print(json.dumps({
        key: result[key]
        for key in (
            "predictor_slice_status", "predictor_slice_coverage", "pp3_supporting_new_variant_count",
            "pp3_supporting_new_variants", "bp4_supporting_new_variant_count",
            "bp4_supporting_new_variants", "candidate_upgrade_count", "source_http_calls", "new_llm_calls",
            "phase33_gate_invariants", "phase4_score_comparison",
        )
    }, ensure_ascii=False, indent=2))
