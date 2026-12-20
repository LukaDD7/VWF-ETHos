"""Replay the frozen live50 v2 cohort and optionally retry its three connection errors."""

from __future__ import annotations

import argparse
import json
import logging
import sqlite3
import time
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path
from urllib.parse import urlsplit

from vwf_agent.adapters.fulltext_slicer import FullTextHit, slice_fulltext_xml_for_allele
from vwf_agent.adapters.local_cohorts import load_local_cohort_cases, match_cases_for_allele
from vwf_agent.env_loader import load_dotenv_if_present
from vwf_agent.excel_ingest import load_clinvar_hgmd_merge
from vwf_agent.llm_extractor import (
    QUOTE_ALLELE_MISMATCH,
    ExtractionBundle,
    extract_from_text_with_llm,
)
from vwf_agent.orchestrator import (
    _append_audit_review_entries,
    _apply_held_evidence_review,
    _prepare_extraction_hit,
)
from vwf_agent.reporter import export_deliverables
from vwf_agent.schemas import (
    CaseFamilyRecord,
    EvidenceItem,
    GatewayRouteSpec,
    NormalizedAllele,
    PathogenicityCard06A,
    PopulationFrequency,
    TechnicalCallReceipt,
)
from vwf_agent.state_machine import AssessmentTarget, VwfReassessmentPipeline
from vwf_agent.store import sha256_bytes, sha256_file

SOURCE = Path("outputs/pilot_exon28_e2e_live50_v2")
MAX_RETRY_ATTEMPTS = 2
_SHOT_COUNTS = {"c.4027A>G": 2, "c.4130C>T": 1}
_LITERATURE_SOURCE_TYPES = {"ORIGINAL_PAPER", "COHORT_SUPPLEMENT", "REVIEW_PAPER", "FUNCTIONAL_ASSAY"}


def _load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _write_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _retry_route(cached_route_digests: set[str]) -> GatewayRouteSpec:
    load_dotenv_if_present()
    # Prevent SDK, HTTP client, or environment-driven debug logs from exposing headers.
    logging.disable(logging.CRITICAL)
    route = GatewayRouteSpec.from_env()
    endpoint = urlsplit(route.base_url)
    route_digest = sha256_bytes(f"{route.base_url}|{route.model_name}".encode())[:12]
    if (
        endpoint.scheme != "https"
        or "boyu" not in (endpoint.hostname or "")
        or endpoint.username is not None
        or endpoint.password is not None
        or endpoint.query
        or endpoint.fragment
        or route.api_key_env != "BOYU_API_KEY"
        or (route.model_name, route.max_tokens, route.timeout_seconds) != ("deepseek-v4.1-flash", 8192, 90.0)
        or cached_route_digests != {route_digest}
    ):
        raise ValueError("Phase 3.3 retry requires the original Boyu route and model settings")
    return route


def _retry_slice(
    receipt: TechnicalCallReceipt, hit: FullTextHit, route: GatewayRouteSpec
) -> tuple[ExtractionBundle | None, list[TechnicalCallReceipt]]:
    if (receipt.status, receipt.error_code) != ("TECHNICAL_UNSCORED", "APIConnectionError"):
        raise ValueError("Only a prior APIConnectionError can be retried")
    if receipt.requested_model != route.model_name:
        raise ValueError("Prior receipt and retry model disagree")
    request = {
        "source_pmid": hit.pmid,
        "allele_key": hit.allele_key,
        "passage_text": hit.verbatim_text,
        "source_locator": hit.locator,
        "route": route,
    }
    _, dry_run = extract_from_text_with_llm(call_key=receipt.call_key, **request)
    if dry_run.request_sha256 != receipt.request_sha256:
        raise ValueError("Retry request differs from the recorded slice request")
    attempts: list[TechnicalCallReceipt] = []
    for number in range(1, MAX_RETRY_ATTEMPTS + 1):
        bundle, outcome = extract_from_text_with_llm(
            call_key=f"{receipt.call_key}:connection-retry{number}",
            execute=True,
            max_retries=0,
            **request,
        )
        if outcome.request_sha256 != receipt.request_sha256:
            raise ValueError("Retry request differs from the recorded slice request")
        if outcome.status != "COMPLETE":
            outcome = outcome.model_copy(update={"status": "TECHNICAL_UNSCORED"})
        attempts.append(outcome)
        if outcome.error_code != "APIConnectionError" or number == MAX_RETRY_ATTEMPTS:
            return bundle, attempts
        time.sleep(1)
    raise AssertionError("Missing retry outcome")


def _resolve_hits(
    conn: sqlite3.Connection,
    row: dict,
    allele: NormalizedAllele,
    receipts: list[TechnicalCallReceipt],
) -> dict[str, FullTextHit]:
    receipts_by_digest = {r.call_key.rsplit(":", 1)[-1]: r for r in receipts}
    hits: dict[str, FullTextHit] = {}
    for locator in row["llm_extraction_input_locators"]:
        pmcid = locator.split(" | ", 1)[0]
        xml_row = conn.execute(
            "SELECT response_json FROM api_cache WHERE cache_key=? AND source='epmc_fulltext_xml'",
            (f"epmc_fulltext_xml:{pmcid}",),
        ).fetchone()
        if xml_row is None:
            raise ValueError(f"Missing cached full text for {pmcid}")
        xml_text = json.loads(xml_row[0])["xml"]
        slices = slice_fulltext_xml_for_allele(xml_text, allele=allele, pmid="", pmcid=pmcid)
        hit, = (h for h in slices.allele_matched_hits if h.locator == locator)
        digest = sha256_bytes(f"{hit.locator}\n{hit.verbatim_text}".encode())[:12]
        receipt = receipts_by_digest[digest]
        pmid = receipt.call_key.rsplit(":", 2)[1]
        hits[receipt.call_key] = hit.model_copy(update={"pmid": pmid})
    if set(hits) != {r.call_key for r in receipts}:
        raise ValueError(f"Cached extraction slices do not match recorded receipts for {allele.allele_key}")
    return hits


def replay(source: Path, output: Path, *, retry_connections: bool, clinvar_audit: dict | None = None) -> None:
    summary = _load_json(source / "e2e_audit_summary.json")
    manifest = _load_json(source / "manifest.json")
    prior_run = summary["run_id"]
    original_receipts = [TechnicalCallReceipt.model_validate(r) for r in _load_json(source / "receipts.json")]
    old_cards = {
        c.allele_key: c for c in map(PathogenicityCard06A.model_validate, _load_json(source / "variant_evidence_cards.json"))
    }
    rows = summary["variants"]
    workbook = Path("data/raw") / summary["input_excel"]
    cohorts = Path("data/cohorts")
    inputs = [workbook, cohorts / "BRNO_AppendixA_2019.pdf", cohorts / "HeartOfEurope_TableS1_2022.pdf"]
    if {p.name: sha256_file(p) for p in inputs} != manifest["input_file_hashes"]:
        raise ValueError("Replay inputs must match the original pilot manifest")
    alleles = {a.allele_key: a for a in load_clinvar_hgmd_merge(workbook)}
    if len(rows) != 50 or {row["allele_key"] for row in rows} != set(old_cards):
        raise ValueError("Replay cohort does not match the 50-variant baseline")

    pending = {}
    snapshots = {}
    cached_route_digests = set()
    with closing(sqlite3.connect((source / "state.sqlite3").resolve().as_uri() + "?mode=ro", uri=True)) as conn:
        for row in rows:
            allele_key = row["allele_key"]
            prefix = f"{prior_run}:llm:{allele_key}:"
            slice_receipts = [
                r for r in original_receipts if r.call_key.startswith(prefix)
                and not r.call_key.endswith(":no-matched-passage")
            ]
            for call_key, hit in _resolve_hits(conn, row, alleles[allele_key], slice_receipts).items():
                receipt = next(r for r in slice_receipts if r.call_key == call_key)
                if (receipt.status, receipt.error_code) == ("TECHNICAL_UNSCORED", "APIConnectionError"):
                    pending[call_key] = (row["canonical_hgvs_c"], receipt, hit)
                    snapshots[call_key] = (hit, None, [])
                elif receipt.status == "COMPLETE":
                    (cache_key, payload), = conn.execute(
                        "SELECT cache_key, response_json FROM api_cache WHERE source='e2e_verified_extraction' AND cache_key GLOB ?",
                        (f"e2e_extraction:{call_key}:*",),
                    ).fetchall()
                    cached_route_digests.add(cache_key.rsplit(":", 1)[-1])
                    data = json.loads(payload)
                    snapshots[call_key] = (hit, ExtractionBundle.model_validate(data["bundle"]), data["warnings"])
                else:
                    raise ValueError(f"Unexpected baseline slice status: {receipt.status}")

    if Counter(hgvs for hgvs, _, _ in pending.values()) != _SHOT_COUNTS:
        raise ValueError("Replay retry scope does not match the three approved slices")
    local_cases, overlaps, cohort_warnings = load_local_cohort_cases(cohorts)
    unique_local = {}
    for row in rows:
        for case in match_cases_for_allele(alleles[row["allele_key"]], local_cases):
            unique_local[case.case_uid] = case
    if len(unique_local) != summary["local_case_count"] or overlaps != summary["cohort_overlaps"]:
        raise ValueError("Local case source no longer reproduces the baseline")

    route = _retry_route(cached_route_digests) if retry_connections else None
    output.mkdir(parents=True, exist_ok=False)
    attempts = []
    retry_audit = []
    terminal = {}
    for call_key, (hgvs, receipt, hit) in pending.items():
        retries = []
        if route is not None:
            bundle, retries = _retry_slice(receipt, hit, route)
            attempts.extend(retries)
            terminal[call_key] = retries[-1]
            snapshots[call_key] = (hit, bundle, [])
        outcome = terminal.get(call_key, receipt)
        retry_audit.append({
            "canonical_hgvs_c": hgvs,
            "source_call_key": call_key,
            "source_locator": hit.locator,
            "attempt_call_keys": [r.call_key for r in retries],
            "outcome": outcome.status,
            "error_code": outcome.error_code,
            "error_message": outcome.error_message,
        })
        _write_json(output / "receipts.json", [r.model_dump() for r in [*original_receipts, *attempts]])

    scoreable_by_allele: dict[str, list[EvidenceItem]] = defaultdict(list)
    held_by_allele: dict[str, list[EvidenceItem]] = defaultdict(list)
    extraction_cases: list[CaseFamilyRecord] = []
    warnings = []
    for hit, bundle, cached_warnings in snapshots.values():
        if bundle is None:
            continue
        key = hit.allele_key
        scoreable, held, cases, new_warnings = _prepare_extraction_hit(
            bundle, allele=alleles[key], scope=old_cards[key].disease_subtype, hit=hit,
        )
        scoreable_by_allele[key].extend(scoreable)
        held_by_allele[key].extend(held)
        extraction_cases.extend(cases)
        warnings.extend((key, warning) for warning in dict.fromkeys([*cached_warnings, *new_warnings]))

    targets = []
    for row in rows:
        key = row["allele_key"]
        card = old_cards[key]
        # Recover only non-literature inputs from the baseline cards. Paper evidence comes
        # from the cached extraction bundle, and is verified again against the original slice.
        non_literature = [
            item for item in [*card.adopted_evidence, *card.excluded_evidence]
            if item.is_database_label_only or item.source_type not in _LITERATURE_SOURCE_TYPES
        ]
        targets.append(AssessmentTarget(
            allele=alleles[key].model_copy(update={"population_freq": PopulationFrequency.model_validate(row["population_frequency"])}),
            disease_subtype=card.disease_subtype,
            inheritance_mode=card.inheritance_mode,
            evidence_items=[*non_literature, *scoreable_by_allele[key]],
        ))
        prefix = f"{prior_run}:llm:{key}:"
        row["llm_receipt_statuses"] = [
            terminal.get(r.call_key, r).status for r in original_receipts if r.call_key.startswith(prefix)
        ]

    all_receipts = [*original_receipts, *attempts]
    run_id = prior_run + "-gate-replay"
    pipeline = VwfReassessmentPipeline(
        run_id=run_id, output_dir=output, execution_mode="live_llm" if retry_connections else "deterministic",
    )
    result = pipeline.run(targets=targets, cases=[*unique_local.values(), *extraction_cases], input_files=inputs, receipts=all_receipts)
    for card in result.cards_06a:
        _apply_held_evidence_review(card, held_by_allele[card.allele_key])
    export_deliverables(
        output_dir=output, manifest=result.manifest, alleles=[t.allele for t in targets],
        cards_06a=result.cards_06a, cards_06b=result.cards_06b, receipts=all_receipts,
    )
    _append_audit_review_entries(
        output / "review_conflict_log.json",
        receipts=[terminal.get(r.call_key, r) for r in original_receipts],
        quarantined=[],
        verification_warnings=warnings,
        held_evidence=[(key, item) for key, items in held_by_allele.items() for item in items],
    )
    review_path = output / "review_conflict_log.json"
    review = _load_json(review_path)
    for entry in _load_json(source / "review_conflict_log.json"):
        if "CONFLICTING_ALLELE_DETECTED" in entry["conflict_categories"]:
            review.append(dict(entry, entry_id=f"E2E-REV-{len(review)+1:04d}"))
    _write_json(review_path, review)

    codes = {"PP4": "pp4_held_count", "PP1": "pp1_held_count", "PS4": "ps4_held_count"}
    for row in rows:
        held = held_by_allele[row["allele_key"]]
        for code, field in codes.items():
            row[field] = sum(item.code.strip().upper() == code for item in held)
        row["quote_allele_mismatch_count"] = sum(item.exclusion_reason == QUOTE_ALLELE_MISMATCH for item in held)
        row["pm3_unconfirmed_phase_held_count"] = sum(
            item.is_unconfirmed_pm3 and item.depends_on_unconfirmed_phase for item in held
        )
        if clinvar_audit is not None and row["allele_key"] == clinvar_audit["allele_key"]:
            row["clinvar_phase33_lookup_status"] = clinvar_audit["conclusion"]
    final_receipts = [terminal.get(r.call_key, r) for r in original_receipts]
    focused_key = "GRCh38:chr12:6019583:C>T"
    before = old_cards[focused_key]
    after = next(c for c in result.cards_06a if c.allele_key == focused_key)
    summary.update({
        "run_id": run_id,
        "execution_mode": "cache_gate_replay_with_targeted_llm_retry" if retry_connections else "cache_gate_replay",
        "source_run_id": prior_run,
        "backfill_source_dirs": [str(source)],
        "shared_cache_path": None,
        "shared_cache_imported_entries": 0,
        "shared_cache_hits": 0,
        "candidate_upgrade_count": sum(c.candidate_class in {"P", "LP"} for c in result.cards_06a),
        "receipt_status_counts": {s: sum(r.status == s for r in all_receipts) for s in summary["receipt_status_counts"]},
        "final_slice_status_counts": dict(Counter(r.status for r in final_receipts if r.stage == "EXTRACT_STRUCTURED_EVIDENCE")),
        "technical_warning_count": sum(r.status in {"TECHNICAL_UNSCORED", "SCHEMA_REJECTED", "QUOTA_BLOCKED"} for r in all_receipts),
        "cached_successful_extraction_slice_count": len(snapshots) - len(pending),
        "source_http_calls": 0,
        "connection_retry_max_attempts_per_slice": MAX_RETRY_ATTEMPTS,
        "connection_retry_attempt_count": len(attempts),
        "connection_retry_outcomes": retry_audit,
        "clinvar_c3952g_a_audit": clinvar_audit,
        "verification_warning_count": len(warnings),
        "warnings": cohort_warnings,
        "case_family_row_count": len(result.cards_06b),
        "focused_gate_replay": {
            "canonical_hgvs_c": "c.3835G>A",
            "adopted_evidence_count_before": len(before.adopted_evidence),
            "adopted_evidence_count_after": len(after.adopted_evidence),
            "adopted_pm3_count_before": sum(item.code == "PM3" for item in before.adopted_evidence),
            "adopted_pm3_count_after": sum(item.code == "PM3" for item in after.adopted_evidence),
            "exclusion_reasons": {e.evidence_id: e.exclusion_reason for e in after.excluded_evidence if not e.is_database_label_only},
        },
    })
    for field in [*codes.values(), "quote_allele_mismatch_count", "pm3_unconfirmed_phase_held_count"]:
        summary[field + "_total"] = sum(row[field] for row in rows)
    _write_json(output / "e2e_audit_summary.json", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--retry-api-connection-errors", action="store_true")
    parser.add_argument("--clinvar-audit", type=Path)
    args = parser.parse_args()
    replay(
        SOURCE, args.output_dir,
        retry_connections=args.retry_api_connection_errors,
        clinvar_audit=_load_json(args.clinvar_audit) if args.clinvar_audit else None,
    )
