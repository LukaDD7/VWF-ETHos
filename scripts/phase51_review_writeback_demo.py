#!/usr/bin/env python3
"""Apply signed review decisions, or run a labeled synthetic writeback demo."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from vwf_agent.review_writeback import ReviewDecision, apply_review_writeback, load_review_decisions

DEFAULT_SOURCE = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase45_local_cohorts"
DEFAULT_OUTPUT = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase51_writeback_dryrun"


def synthetic_decisions(source_dir: Path) -> list[ReviewDecision]:
    """Two deliberately simulated signatures exercising both review branches."""
    summary = json.loads((source_dir / "e2e_audit_summary.json").read_text(encoding="utf-8"))
    allele_keys = {row["canonical_hgvs_c"]: row["allele_key"] for row in summary["variants"]}
    cards = json.loads((source_dir / "variant_evidence_cards.json").read_text(encoding="utf-8"))
    conflict_card = next(card for card in cards if card["allele_key"] == allele_keys["c.4277G>C"])
    return [
        ReviewDecision(
            target_type="VARIANT_06A",
            target_id=conflict_card["card_id"],
            reviewer_1_opinion="VUS",
            reviewer_2_opinion="VUS",
            final_signed_conclusion="VUS",
            signed_by="SYNTHETIC_TEST_ONLY_REVIEWER",
            signed_at_iso="2026-12-20T00:00:00Z",
            review_record_type="SYNTHETIC_TEST_ONLY",
        ),
        ReviewDecision(
            target_type="VARIANT_06A",
            target_id=allele_keys["c.3797C>A"],
            reviewer_1_opinion="VUS",
            reviewer_2_opinion="REVIEW_REQUIRED",
            arbitration_note="SYNTHETIC_TEST_ONLY: simulated arbitration resolves to VUS for this exercise.",
            final_signed_conclusion="VUS",
            signed_by="SYNTHETIC_TEST_ONLY_ARBITRATOR",
            signed_at_iso="2026-12-20T00:00:00Z",
            review_record_type="SYNTHETIC_TEST_ONLY",
        ),
    ]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--decisions-json", type=Path)
    inputs.add_argument("--synthetic-demo", action="store_true")
    args = parser.parse_args()
    decisions = (
        synthetic_decisions(args.source_dir)
        if args.synthetic_demo else load_review_decisions(args.decisions_json)
    )
    audit = apply_review_writeback(args.source_dir, decisions, args.output_dir)
    print(json.dumps({
        key: audit[key] for key in (
            "review_record_type", "decision_count", "changed_variant_card_count",
            "changed_review_entry_count", "ai_payload_immutable", "source_unchanged",
            "llm_calls", "source_http_calls",
        )
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
