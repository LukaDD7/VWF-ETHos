#!/usr/bin/env python3
"""Resumable, cache-only Phase 4.4 replay of the Phase 4.3 XML slices."""

from __future__ import annotations

import json
import logging
import os
import csv
import sqlite3
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlsplit

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from vwf_agent.adapters.fulltext_slicer import FullTextHit  # noqa: E402
from vwf_agent.adapters.predictors import PredictorSliceAdapter  # noqa: E402
from vwf_agent.env_loader import load_dotenv_if_present  # noqa: E402
from vwf_agent.excel_ingest import load_clinvar_hgmd_merge  # noqa: E402
from vwf_agent.llm_extractor import (  # noqa: E402
    QUOTE_ALLELE_MISMATCH,
    ExtractionBundle,
    extract_from_text_with_llm,
)
from vwf_agent.orchestrator import (  # noqa: E402
    _append_audit_review_entries,
    _apply_held_evidence_review,
    _prepare_extraction_hit,
)
from vwf_agent.reporter import export_deliverables  # noqa: E402
from vwf_agent.rules_06a import evaluate_06a  # noqa: E402
from vwf_agent.rules_06b import evaluate_06b  # noqa: E402
from vwf_agent.schemas import (  # noqa: E402
    CaseFamilyRecord,
    CaseSubtypeCard06B,
    EvidenceItem,
    GatewayRouteSpec,
    PathogenicityCard06A,
    PopulationFrequency,
    RunManifest,
    TechnicalCallReceipt,
)
from vwf_agent.llm_extractor import deduplicate_cases  # noqa: E402
from vwf_agent.store import sha256_bytes, sha256_file  # noqa: E402

BASE = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_gate_replay_retry2"
PHASE4_BASE = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase4_replay"
PHASE43 = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase43_coverage"
SLICES_PATH = PHASE43 / "new_allele_matched_slices.json"
PREDICTORS = PROJECT_ROOT / "data/predictors/vwf_exon28_pilot50_predictors.tsv"
SOURCE_OUTPUT = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase44_llm77"
OUTPUT = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase44_1_fixed"
CHECKPOINT = OUTPUT / "phase44_1_checkpoint.json"
RUN_ID = "pilot-exon28-e2e-live50-v2-phase44-1-fixed"
SOURCE_RUN_ID = "pilot-exon28-e2e-live50-v2-phase44-llm77"
RISK_VARIANTS = (
    "c.4196G>A", "c.3842T>G", "c.4000C>T", "c.4079T>C",
    "c.4094T>C", "c.4241T>G", "c.4277G>C", "c.4103T>C",
)


def _load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _write_json(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def _safe_live_route() -> GatewayRouteSpec:
    for name in list(os.environ):
        if name.startswith(("VWF_", "BOYU_", "OPENAI_", "DASHSCOPE_", "NCBI_", "PUBMED_")):
            os.environ.pop(name, None)
    loaded = load_dotenv_if_present(PROJECT_ROOT / ".env")
    logging.disable(logging.CRITICAL)
    route = GatewayRouteSpec.from_env()
    endpoint = urlsplit(route.base_url)
    if (
        endpoint.scheme != "https"
        or "boyu" not in (endpoint.hostname or "").lower()
        or endpoint.username is not None
        or endpoint.password is not None
        or endpoint.query
        or endpoint.fragment
        or route.api_key_env != "BOYU_API_KEY"
        or (route.model_name, route.max_tokens, route.timeout_seconds, route.temperature)
        != ("deepseek-v4.1-flash", 8192, 90.0, 0.0)
        or not os.environ.get(route.api_key_env)
    ):
        raise ValueError("Phase 4.4 requires the configured Boyu route and requested model settings")
    return route


def _make_hit(record: dict, allele_key: str, *, extra_context: str = "") -> FullTextHit:
    quote = record["verbatim_quote"]
    row_text = None
    if record["locator"].split(" | ", 1)[-1].startswith("Table"):
        row_text = quote.split("] ", 1)[1] if quote.startswith("[Header: ") and "] " in quote else quote
    return FullTextHit(
        pmid=str(record["pmid"]),
        pmcid=record.get("pmcid"),
        source_provider=record["source_provider"],
        content_scope=record["content_scope"],
        allele_key=allele_key,
        section_type="TABLE_ROW" if row_text is not None else "PARAGRAPH",
        locator=record["locator"],
        matched_tokens=record["matched_tokens"],
        allele_match_verdict="ALLELE_MATCHED",
        verbatim_text=quote + extra_context,
        table_row_text=row_text,
    )


def _pmc10400659_vwf_context() -> str:
    db_path = PHASE43 / "state.sqlite3"
    key = "ncbi_pmc_fulltext_xml:PMC10400659"
    with closing(sqlite3.connect(db_path.resolve().as_uri() + "?mode=ro", uri=True)) as connection:
        row = connection.execute(
            "SELECT response_json FROM api_cache WHERE cache_key=?", (key,)
        ).fetchone()
    if row is None:
        raise ValueError("Cached PMC10400659 XML is required to verify the VWF table-row context")
    root = ET.fromstring(json.loads(row[0])["xml"])
    local = lambda tag: tag.rsplit("}", 1)[-1] if "}" in tag else tag
    for table in (node for node in root.iter() if local(node.tag) == "table-wrap"):
        label = next((" ".join("".join(node.itertext()).split()) for node in table if local(node.tag) == "label"), "")
        if label != "Table 1":
            continue
        rows = [node for node in table.iter() if local(node.tag) == "tr"]
        for row_number, tr in enumerate(rows, start=1):
            cells = [cell for cell in tr if local(cell.tag) in {"td", "th"}]
            values = [" ".join("".join(cell.itertext()).split()) for cell in cells]
            row_text = " | ".join(values)
            if row_number != 53 or "4103" not in row_text or "1368" not in row_text:
                continue
            for gene_row_number, gene_tr in enumerate(rows, start=1):
                for cell in gene_tr:
                    if local(cell.tag) not in {"td", "th"}:
                        continue
                    value = " ".join("".join(cell.itertext()).split())
                    rowspan = int(cell.attrib.get("rowspan", "1"))
                    if value == "VWF" and gene_row_number <= row_number < gene_row_number + rowspan:
                        return (
                            f"\n[Non-quoted table context: the merged Gene cell VWF at Table 1 row "
                            f"{gene_row_number} spans {rowspan} rows and includes this row.]"
                        )
            raise ValueError("PMC10400659 target row has no verified inherited VWF gene cell")
    raise ValueError("PMC10400659 Table 1 row 53 could not be verified against the cached XML")


def _checkpoint_payload() -> dict:
    if CHECKPOINT.exists():
        return _load_json(CHECKPOINT)
    previous = _load_json(SOURCE_OUTPUT / "phase44_checkpoint.json")
    return {
        **previous,
        "source_checkpoint": str((SOURCE_OUTPUT / "phase44_checkpoint.json").relative_to(PROJECT_ROOT)),
        "source_run_id": SOURCE_RUN_ID,
        "source_http_calls": 0,
    }


def _record_quota_short_circuit(
    *, records: list[dict], start_index: int, alleles_by_hgvs: dict, checkpoint: dict, route: GatewayRouteSpec
) -> None:
    for record in records[start_index:]:
        allele = alleles_by_hgvs[record["variant"]]
        digest = sha256_bytes(f"{record['locator']}\n{record['verbatim_quote']}".encode())[:12]
        call_key = f"{RUN_ID}:llm:{allele.allele_key}:{record['pmid']}:{digest}"
        if call_key in checkpoint["processed"]:
            continue
        request_hash = sha256_bytes(json.dumps(record, ensure_ascii=False, sort_keys=True).encode())
        receipt = {
            "call_key": call_key,
            "stage": "EXTRACT_STRUCTURED_EVIDENCE",
            "status": "QUOTA_BLOCKED",
            "requested_model": route.model_name,
            "request_sha256": request_hash,
            "error_code": "BATCH_SHORT_CIRCUITED_AFTER_QUOTA_BLOCK",
            "error_message": "Slice not called because an earlier request was blocked by gateway quota.",
            "elapsed_seconds": 0.0,
        }
        checkpoint["processed"][call_key] = {"receipt": receipt, "bundle": None}
        _write_json(CHECKPOINT, checkpoint)
        _write_json(OUTPUT / "receipts.json", _all_receipts(checkpoint))


def _all_receipts(checkpoint: dict) -> list[dict]:
    existing = _load_json(BASE / "receipts.json")
    phase44_history = _load_json(SOURCE_OUTPUT / "receipts.json")
    historical = [
        item for item in phase44_history
        if item.get("call_key", "").startswith(f"{SOURCE_RUN_ID}:llm:")
    ]
    repaired = [
        value["receipt"] for key, value in checkpoint["processed"].items()
        if key.startswith(f"{RUN_ID}:llm:")
    ]
    return [*existing, *historical, *repaired]


def _gate_counts(cards: list[PathogenicityCard06A]) -> dict[str, int]:
    items = [item for card in cards for item in card.excluded_evidence]
    reasons = [item.exclusion_reason for item in items]
    return {
        "PP1_held": sum(reason == "PP1_REQUIRES_FAMILY_LEVEL_COSEGREGATION_OF_MULTIPLE_AFFECTED_MEMBERS" for reason in reasons),
        "PS4_held": sum(reason == "PS4_REQUIRES_MULTIPLE_INDEPENDENT_PROBANDS_OR_CASE_CONTROL_SUPPORT" for reason in reasons),
        "PP4_held": sum(item.code.strip().upper() == "PP4" and not item.is_database_label_only for item in items),
        "QUOTE_ALLELE_MISMATCH": sum(reason == QUOTE_ALLELE_MISMATCH for reason in reasons),
        "PS4_normal_phenotype_conflict_held": sum(reason == "PS4_NORMAL_PHENOTYPE_CONFLICT" for reason in reasons),
        "PS3_experimental_validation_held": sum(
            reason in {
                "PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED",
                "PS3_VARIANT_SUMMARY_NOT_ADMISSIBLE",
                "PS3_MISSING_EXPERIMENTAL_CONTROLS",
            }
            for reason in reasons
        ),
        "PS3_PP4_same_quote_conflict_held": sum(reason == "PS3_PS4_PP4_SAME_QUOTE_CONFLICT" for reason in reasons),
        "PP4_dual_gene_unconfirmed_phase_held": sum(reason == "PP4_DUAL_GENE_UNCONFIRMED_PHASE" for reason in reasons),
        "PM3_unconfirmed_phase_held": sum(
            item.is_unconfirmed_pm3 and item.depends_on_unconfirmed_phase
            for card in cards for item in card.excluded_evidence
        ),
    }


def _risk_variant_report(
    records: list[dict], checkpoint: dict, alleles_by_hgvs: dict, cards: list[PathogenicityCard06A],
    rejected_source_keys: set[str],
) -> dict[str, dict]:
    cards_by_allele = {card.allele_key: card for card in cards}
    result: dict[str, dict] = {}
    for variant in RISK_VARIANTS:
        variant_records = [record for record in records if record["variant"] == variant]
        allele = alleles_by_hgvs[variant]
        receipts_by_call = {}
        for record in variant_records:
            digest = sha256_bytes(f"{record['locator']}\n{record['verbatim_quote']}".encode())[:12]
            source_call_key = f"{SOURCE_RUN_ID}:llm:{allele.allele_key}:{record['pmid']}:{digest}"
            live_call_key = f"{RUN_ID}:llm:{allele.allele_key}:{record['pmid']}:{digest}"
            call_key = live_call_key if source_call_key in rejected_source_keys else source_call_key
            receipt = checkpoint["processed"].get(call_key, {}).get("receipt")
            if receipt:
                receipts_by_call[call_key] = receipt
        source_keys = {(record["pmid"], record["locator"]) for record in variant_records}
        card = cards_by_allele[allele.allele_key]
        evidence = [
            item for item in [*card.adopted_evidence, *card.excluded_evidence]
            if (item.source_pmid, item.source_locator) in source_keys
        ]
        held_evidence = [
            item for item in evidence
            if item.exclusion_reason in {
                QUOTE_ALLELE_MISMATCH,
                "PP1_REQUIRES_FAMILY_LEVEL_COSEGREGATION_OF_MULTIPLE_AFFECTED_MEMBERS",
                "PS4_REQUIRES_MULTIPLE_INDEPENDENT_PROBANDS_OR_CASE_CONTROL_SUPPORT",
                "PP4_REQUIRES_VWD_2B_SPECIFIC_PHENOTYPE_EVIDENCE",
                "PHASE_UNCONFIRMED_AWAITING_INDEPENDENT_EVIDENCE",
                "PS4_NORMAL_PHENOTYPE_CONFLICT",
                "PS3_ASSAY_VERIFICATION_REQUIRED",
                "PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED",
                "PS3_VARIANT_SUMMARY_NOT_ADMISSIBLE",
                "PS3_MISSING_EXPERIMENTAL_CONTROLS",
                "PS3_PS4_PP4_SAME_QUOTE_CONFLICT",
                "PP4_DUAL_GENE_UNCONFIRMED_PHASE",
            }
        ]
        source_rows = []
        for record in variant_records:
            digest = sha256_bytes(f"{record['locator']}\n{record['verbatim_quote']}".encode())[:12]
            source_call_key = f"{SOURCE_RUN_ID}:llm:{allele.allele_key}:{record['pmid']}:{digest}"
            live_call_key = f"{RUN_ID}:llm:{allele.allele_key}:{record['pmid']}:{digest}"
            call_key = live_call_key if source_call_key in rejected_source_keys else source_call_key
            source_rows.append({
                "pmid": record["pmid"],
                "pmcid": record["pmcid"],
                "locator": record["locator"],
                "matched_tokens": record["matched_tokens"],
                "extraction_status": receipts_by_call.get(call_key, {}).get("status", "MISSING"),
                "extracted_evidence_codes": [
                    item.code for item in evidence
                    if item.source_pmid == record["pmid"] and item.source_locator == record["locator"]
                ],
            })
        result[variant] = {
            "new_slice_count": len(variant_records),
            "slice_terminal_counts": dict(sorted(Counter(
                item.get("status") for item in receipts_by_call.values()
            ).items())),
            "source_slices": source_rows,
            "gated_evidence": [
                {
                    "code": item.code,
                    "source_pmid": item.source_pmid,
                    "source_locator": item.source_locator,
                    "exclusion_reason": item.exclusion_reason,
                    "quote": item.verbatim_quote,
                }
                for item in held_evidence
            ],
            "adopted_evidence_codes_from_new_slices": [
                item.code for item in card.adopted_evidence
                if (item.source_pmid, item.source_locator) in source_keys
            ],
        }
    result["c.4277G>C"]["protein_conflict_audit"] = {
        "pmcid": "PMC9278302",
        "table": "Table 3, row 7",
        "table_protein": "p.Arg1426Phe",
        "paragraph_protein": "p.Arg1426Pro",
        "canonical_workbook_protein": alleles_by_hgvs["c.4277G>C"].canonical_hgvs_p,
        "recorded_as_conflict_for_human_review": True,
    }
    return result


def _main() -> None:
    if OUTPUT.exists() and not CHECKPOINT.exists():
        raise FileExistsError(f"Phase 4.4 output exists without a resumable checkpoint: {OUTPUT}")
    route = _safe_live_route()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    source_summary = _load_json(BASE / "e2e_audit_summary.json")
    phase44_old_summary = _load_json(SOURCE_OUTPUT / "e2e_audit_summary.json")
    phase4_summary = _load_json(PHASE4_BASE / "e2e_audit_summary.json")
    base_receipts = _load_json(BASE / "receipts.json")
    baseline_complete = [
        item for item in base_receipts
        if item.get("stage") == "EXTRACT_STRUCTURED_EVIDENCE" and item.get("status") == "COMPLETE"
    ]
    if len(baseline_complete) != 13:
        raise ValueError(f"Expected 13 reusable COMPLETE baseline slices, found {len(baseline_complete)}")
    if phase4_summary.get("predictor_slice_status") != "CONFIGURED":
        raise ValueError("The existing Phase 4 predictor replay is not CONFIGURED")
    if len(source_summary["variants"]) != 50:
        raise ValueError("Baseline cohort must contain 50 alleles")

    records = _load_json(SLICES_PATH)
    if len(records) != 77 or any(item.get("content_scope") != "FULLTEXT_XML" for item in records):
        raise ValueError("Phase 4.4 requires exactly 77 FULLTEXT_XML slices")
    workbook_alleles = load_clinvar_hgmd_merge(PROJECT_ROOT / "data/raw" / source_summary["input_excel"])
    workbook_by_key = {allele.allele_key: allele for allele in workbook_alleles}
    baseline_rows = {row["allele_key"]: row for row in source_summary["variants"]}
    if len(baseline_rows) != 50 or not set(baseline_rows).issubset(workbook_by_key):
        raise ValueError("Baseline cohort keys do not match the original workbook")
    alleles = [
        workbook_by_key[key].model_copy(update={
            "population_freq": PopulationFrequency.model_validate(baseline_rows[key]["population_frequency"]),
        })
        for key in baseline_rows
    ]
    alleles_by_hgvs = {allele.canonical_hgvs_c: allele for allele in alleles}
    if len(alleles_by_hgvs) != 50 or any(item["variant"] not in alleles_by_hgvs for item in records):
        raise ValueError("A Phase 4.3 slice does not map to the baseline workbook allele set")

    checkpoint = _checkpoint_payload()
    rejected_source_keys = {
        key for key, value in checkpoint["processed"].items()
        if key.startswith(f"{SOURCE_RUN_ID}:llm:")
        and value.get("receipt", {}).get("status") == "SCHEMA_REJECTED"
    }
    if len(rejected_source_keys) != 6:
        raise ValueError(f"Expected exactly six historical SCHEMA_REJECTED slices, found {len(rejected_source_keys)}")
    if checkpoint.get("quota_blocked"):
        _record_quota_short_circuit(records=records, start_index=0, alleles_by_hgvs=alleles_by_hgvs, checkpoint=checkpoint, route=route)
    else:
        total = len(records)
        for index, record in enumerate(records):
            allele = alleles_by_hgvs[record["variant"]]
            digest = sha256_bytes(f"{record['locator']}\n{record['verbatim_quote']}".encode())[:12]
            source_call_key = f"{SOURCE_RUN_ID}:llm:{allele.allele_key}:{record['pmid']}:{digest}"
            call_key = f"{RUN_ID}:llm:{allele.allele_key}:{record['pmid']}:{digest}"
            if call_key in checkpoint["processed"]:
                continue
            if source_call_key not in rejected_source_keys:
                continue
            extra_context = _pmc10400659_vwf_context() if record["pmcid"] == "PMC10400659" and record["locator"].endswith("Table 1 | row#53") else ""
            hit = _make_hit(record, allele.allele_key, extra_context=extra_context)
            call = extract_from_text_with_llm(
                call_key=call_key,
                source_pmid=str(record["pmid"]),
                allele_key=allele.allele_key,
                passage_text=hit.verbatim_text,
                source_locator=hit.locator,
                route=route,
                execute=True,
                max_retries=0,
            )
            bundle, receipt = call
            checkpoint["processed"][call_key] = {
                "receipt": receipt.model_dump(),
                "bundle": bundle.model_dump() if bundle is not None else None,
                "slice_index": index,
                "source_call_key": source_call_key,
                "source_http_calls": 0,
            }
            checkpoint["source_http_calls"] = 0
            if receipt.status == "QUOTA_BLOCKED":
                checkpoint["quota_blocked"] = True
            _write_json(CHECKPOINT, checkpoint)
            _write_json(OUTPUT / "receipts.json", _all_receipts(checkpoint))
            print(f"processed slice {index + 1}/{total}: {receipt.status}", flush=True)
            if checkpoint["quota_blocked"]:
                _record_quota_short_circuit(
                    records=records, start_index=index + 1, alleles_by_hgvs=alleles_by_hgvs, checkpoint=checkpoint, route=route
                )
                break

    checkpoint = _checkpoint_payload()
    baseline_cards = [PathogenicityCard06A.model_validate(value) for value in _load_json(PHASE4_BASE / "variant_evidence_cards.json")]
    baseline_card_map = {card.allele_key: card for card in baseline_cards}
    phase44_old_cards = [PathogenicityCard06A.model_validate(item) for item in _load_json(SOURCE_OUTPUT / "variant_evidence_cards.json")]
    phase44_old_card_map = {card.allele_key: card for card in phase44_old_cards}
    if set(baseline_card_map) != {allele.allele_key for allele in alleles}:
        raise ValueError("Predictor replay cards do not match the baseline workbook")
    held_by_allele: dict[str, list[EvidenceItem]] = defaultdict(list)
    scoreable_by_allele: dict[str, list[EvidenceItem]] = defaultdict(list)
    new_cases: list[CaseFamilyRecord] = []
    verification_warnings: list[tuple[str, str]] = []
    for record in records:
        allele = alleles_by_hgvs[record["variant"]]
        digest = sha256_bytes(f"{record['locator']}\n{record['verbatim_quote']}".encode())[:12]
        source_call_key = f"{SOURCE_RUN_ID}:llm:{allele.allele_key}:{record['pmid']}:{digest}"
        live_call_key = f"{RUN_ID}:llm:{allele.allele_key}:{record['pmid']}:{digest}"
        call_key = live_call_key if source_call_key in rejected_source_keys else source_call_key
        processed = checkpoint["processed"].get(call_key, {})
        if processed.get("receipt", {}).get("status") != "COMPLETE" or not processed.get("bundle"):
            continue
        extra_context = _pmc10400659_vwf_context() if record["pmcid"] == "PMC10400659" and record["locator"].endswith("Table 1 | row#53") else ""
        hit = _make_hit(record, allele.allele_key, extra_context=extra_context)
        bundle = ExtractionBundle.model_validate(processed["bundle"])
        scoreable, held, cases, warnings = _prepare_extraction_hit(
            bundle, allele=allele, scope=baseline_card_map[allele.allele_key].disease_subtype, hit=hit
        )
        scoreable_by_allele[allele.allele_key].extend(scoreable)
        held_by_allele[allele.allele_key].extend(held)
        new_cases.extend(cases)
        verification_warnings.extend((allele.allele_key, warning) for warning in warnings)

    final_cards: list[PathogenicityCard06A] = []
    comparison_rows: list[dict] = []
    for allele in alleles:
        old_card = baseline_card_map[allele.allele_key]
        evaluated = evaluate_06a(
            allele=allele,
            disease_subtype=old_card.disease_subtype,
            inheritance_mode=old_card.inheritance_mode,
            evidence_items=[*old_card.adopted_evidence, *scoreable_by_allele[allele.allele_key]],
        )
        old_nonpredictor_exclusions = [item for item in old_card.excluded_evidence if item.source_type != "PREDICTOR"]
        card = evaluated.model_copy(update={
            "card_id": old_card.card_id,
            "baseline_clinvar_class": old_card.baseline_clinvar_class,
            "baseline_hgmd_tag": old_card.baseline_hgmd_tag,
            "excluded_evidence": [*old_nonpredictor_exclusions, *evaluated.excluded_evidence],
            "human_review_required": old_card.human_review_required or evaluated.human_review_required,
            "human_review_reasons": list(dict.fromkeys([*old_card.human_review_reasons, *evaluated.human_review_reasons])),
            "status": old_card.status if old_card.human_review_required else evaluated.status,
            "expert_signoff": old_card.expert_signoff,
        })
        _apply_held_evidence_review(card, held_by_allele[allele.allele_key])
        final_cards.append(card)
        comparison_old = phase44_old_card_map[allele.allele_key]
        comparison_rows.append({
            "canonical_hgvs_c": allele.canonical_hgvs_c,
            "allele_key": allele.allele_key,
            "adopted_evidence_before": len(comparison_old.adopted_evidence),
            "adopted_evidence_after": len(card.adopted_evidence),
            "adopted_evidence_delta": len(card.adopted_evidence) - len(comparison_old.adopted_evidence),
            "candidate_class_before": comparison_old.candidate_class,
            "candidate_class_after": card.candidate_class,
            "tavtigian_points_before": comparison_old.tavtigian_points,
            "tavtigian_points_after": card.tavtigian_points,
            "tavtigian_points_delta": (card.tavtigian_points or 0) - (comparison_old.tavtigian_points or 0),
            "phase44_new_slice_count": sum(item["variant"] == allele.canonical_hgvs_c for item in records),
            "phase44_complete_slice_count": sum(
                record_item["variant"] == allele.canonical_hgvs_c
                and checkpoint["processed"].get(
                    (
                        f"{RUN_ID}:llm:{allele.allele_key}:{record_item['pmid']}:{sha256_bytes((record_item['locator'] + chr(10) + record_item['verbatim_quote']).encode())[:12]}"
                        if f"{SOURCE_RUN_ID}:llm:{allele.allele_key}:{record_item['pmid']}:{sha256_bytes((record_item['locator'] + chr(10) + record_item['verbatim_quote']).encode())[:12]}" in rejected_source_keys
                        else f"{SOURCE_RUN_ID}:llm:{allele.allele_key}:{record_item['pmid']}:{sha256_bytes((record_item['locator'] + chr(10) + record_item['verbatim_quote']).encode())[:12]}"
                    ), {}
                ).get("receipt", {}).get("status") == "COMPLETE"
                for record_item in records
            ),
            "phase44_gate_held_counts": {
                code: sum(item.code.strip().upper() == code for item in held_by_allele[allele.allele_key])
                for code in ("PP1", "PS4", "PP4")
            },
        })

    predictor_adapter = PredictorSliceAdapter(PREDICTORS)
    predictor_audit = {
        allele.canonical_hgvs_c: old_row
        for old_row in phase4_summary["predictor_variant_audit"]
        for allele in alleles
        if old_row["allele_key"] == allele.allele_key
    }
    old_case_cards = [CaseSubtypeCard06B.model_validate(item) for item in _load_json(PHASE4_BASE / "case_family_evidence_table.json")]
    new_case_cards = [evaluate_06b(case) for case in deduplicate_cases(new_cases)]
    merged_case_cards: dict[str, CaseSubtypeCard06B] = {card.case_uid: card for card in old_case_cards}
    for card in new_case_cards:
        existing = merged_case_cards.get(card.case_uid)
        if existing is None:
            merged_case_cards[card.case_uid] = card
            continue
        merged_case_cards[card.case_uid] = existing.model_copy(update={
            "allele_keys": list(dict.fromkeys([*existing.allele_keys, *card.allele_keys])),
            "supporting_findings": list(dict.fromkeys([*existing.supporting_findings, *card.supporting_findings])),
            "missing_tests": list(dict.fromkeys([*existing.missing_tests, *card.missing_tests])),
            "differential_notes": list(dict.fromkeys([*existing.differential_notes, *card.differential_notes])),
            "human_review_required": existing.human_review_required or card.human_review_required,
            "human_review_reasons": list(dict.fromkeys([*existing.human_review_reasons, *card.human_review_reasons])),
        })
    case_cards = list(merged_case_cards.values())

    old_manifest = _load_json(PHASE4_BASE / "manifest.json")
    old_manifest.update({
        "run_id": RUN_ID,
        "execution_mode": "live_llm",
        "generated_at_iso": datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z"),
        "predictor_slice_status": "CONFIGURED",
        "predictor_slice_path": str(PREDICTORS.relative_to(PROJECT_ROOT)),
        "input_file_hashes": {**old_manifest.get("input_file_hashes", {}), PREDICTORS.name: sha256_file(PREDICTORS)},
        "n_alleles": len(alleles),
        "n_cases": len(case_cards),
        "n_06a_cards": len(final_cards),
        "n_06b_cards": len(case_cards),
    })
    receipts = _all_receipts(checkpoint)
    export_deliverables(
        output_dir=OUTPUT,
        manifest=RunManifest.model_validate({key: value for key, value in old_manifest.items() if key not in {"predictor_slice_status", "predictor_slice_path"}}),
        alleles=alleles,
        cards_06a=final_cards,
        cards_06b=case_cards,
        receipts=[TechnicalCallReceipt.model_validate(item) for item in receipts],
    )

    historical_review = _load_json(PHASE4_BASE / "review_conflict_log.json")
    _write_json(OUTPUT / "review_conflict_log.json", historical_review)
    new_receipts = [
        value["receipt"] for key, value in checkpoint["processed"].items()
        if key.startswith(f"{RUN_ID}:llm:")
    ]
    _append_audit_review_entries(
        OUTPUT / "review_conflict_log.json",
        receipts=[TechnicalCallReceipt.model_validate(item) for item in new_receipts],
        quarantined=[],
        verification_warnings=verification_warnings,
        held_evidence=[(key, item) for key, values in held_by_allele.items() for item in values],
    )
    conflict_log = _load_json(OUTPUT / "review_conflict_log.json")
    conflict_log.append({
        "entry_id": f"E2E-REV-{len(conflict_log) + 1:04d}",
        "target_type": "VARIANT_06A",
        "target_id": alleles_by_hgvs["c.4277G>C"].allele_key,
        "conflict_categories": [
            "SOURCE_PROTEIN_ANNOTATION_CONFLICT",
            "PMC9278302_TABLE3_PARG1426PHE_VS_PARG1426PRO_TEXT",
        ],
        "agent_candidate": "SOURCE_ANNOTATION_CONFLICT_REQUIRES_HUMAN_REVIEW",
        "missing_evidence": [
            "Reconcile p.Arg1426Phe in Table 3 row 7 with p.Arg1426Pro in the discussion and canonical c.4277G>C mapping."
        ],
        "rule_version": "PHASE4_SOURCE_CONFLICT_AUDIT",
        "created_at_iso": datetime.now(timezone.utc).isoformat(),
    })
    _write_json(OUTPUT / "review_conflict_log.json", conflict_log)
    conflict_reason = (
        "Source protein annotation conflict in PMC9278302 Table 3 row 7, which reports "
        "p.Arg1426Phe, while the discussion reports p.Arg1426Pro for c.4277G>C."
    )
    target_card = next(card for card in final_cards if card.allele_key == alleles_by_hgvs["c.4277G>C"].allele_key)
    target_card.conflicts = list(dict.fromkeys([*target_card.conflicts, conflict_reason]))
    target_card.human_review_required = True
    target_card.status = "NEEDS_HUMAN_REVIEW"
    target_card.human_review_reasons = list(dict.fromkeys([*target_card.human_review_reasons, conflict_reason]))
    _write_json(OUTPUT / "variant_evidence_cards.json", [card.model_dump() for card in final_cards])
    with (OUTPUT / "variant_evidence_cards.csv").open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.writer(stream)
        writer.writerow([
            "card_id", "allele_key", "disease_subtype", "inheritance_mode", "rule_set_id",
            "baseline_clinvar_class", "baseline_hgmd_tag", "adopted_codes", "excluded_codes",
            "combination_path", "candidate_class", "status", "tavtigian_points",
            "tavtigian_auxiliary_class", "conflicts", "missing_evidence", "human_review_required",
            "expert_final_conclusion",
        ])
        for card in final_cards:
            writer.writerow([
                card.card_id, card.allele_key, card.disease_subtype, card.inheritance_mode,
                card.rule_set_id, card.baseline_clinvar_class or "", card.baseline_hgmd_tag or "",
                "; ".join(f"{item.code}({item.strength})" for item in card.adopted_evidence),
                "; ".join(f"{item.code}:{item.exclusion_reason}" for item in card.excluded_evidence),
                card.combination_path, card.candidate_class, card.status,
                "" if card.tavtigian_points is None else card.tavtigian_points,
                card.tavtigian_auxiliary_class or "", " | ".join(card.conflicts),
                " | ".join(card.missing_evidence), card.human_review_required,
                card.expert_signoff.final_conclusion or "",
            ])
    conflict_export = OUTPUT / "review_conflict_log.json"
    current_conflict_log = _load_json(conflict_export)
    if not any(
        entry.get("target_id") == target_card.allele_key
        and "SOURCE_PROTEIN_ANNOTATION_CONFLICT" in entry.get("conflict_categories", [])
        for entry in current_conflict_log
    ):
        current_conflict_log.append({
            "entry_id": f"E2E-REV-{len(current_conflict_log) + 1:04d}",
            "target_type": "VARIANT_06A",
            "target_id": target_card.allele_key,
            "conflict_categories": ["SOURCE_PROTEIN_ANNOTATION_CONFLICT", "PMC9278302_TABLE3_PARG1426PHE_VS_PARG1426PRO_TEXT"],
            "agent_candidate": "SOURCE_ANNOTATION_CONFLICT_REQUIRES_HUMAN_REVIEW",
            "missing_evidence": [conflict_reason],
            "rule_version": "PHASE4_SOURCE_CONFLICT_AUDIT",
            "created_at_iso": datetime.now(timezone.utc).isoformat(),
        })
        _write_json(conflict_export, current_conflict_log)

    current_phase44_values = [
        value for key, value in checkpoint["processed"].items()
        if key.startswith(f"{RUN_ID}:llm:")
        or (key.startswith(f"{SOURCE_RUN_ID}:llm:") and key not in rejected_source_keys)
    ]
    slice_counts = Counter(value["receipt"]["status"] for value in current_phase44_values)
    for status in ("COMPLETE", "TECHNICAL_UNSCORED", "QUOTA_BLOCKED", "SCHEMA_REJECTED"):
        slice_counts.setdefault(status, 0)
    old_candidate_upgrades = sum(card.candidate_class in {"P", "LP"} for card in phase44_old_cards)
    new_candidate_upgrades = sum(card.candidate_class in {"P", "LP"} for card in final_cards)
    old_gate_counts = _gate_counts(phase44_old_cards)
    new_gate_counts = _gate_counts(final_cards)
    prompt_tokens = sum(value["receipt"].get("prompt_tokens") or 0 for value in current_phase44_values)
    completion_tokens = sum(value["receipt"].get("completion_tokens") or 0 for value in current_phase44_values)
    reasoning_tokens = sum(value["receipt"].get("reasoning_tokens") or 0 for value in current_phase44_values)
    historical_tokens = {
        field: sum((receipt.get(field) or 0) for receipt in baseline_complete)
        for field in ("prompt_tokens", "completion_tokens", "reasoning_tokens")
    }
    final_summary = dict(phase44_old_summary)
    current_phase44_values = [
        value for key, value in checkpoint["processed"].items()
        if key.startswith(f"{RUN_ID}:llm:")
        or (key.startswith(f"{SOURCE_RUN_ID}:llm:") and key not in rejected_source_keys)
    ]
    repaired_tokens = {
        field: sum(
            (value.get("receipt", {}).get(field) or 0)
            for key, value in checkpoint["processed"].items()
            if key.startswith(f"{RUN_ID}:llm:")
        )
        for field in ("prompt_tokens", "completion_tokens", "reasoning_tokens")
    }
    final_summary.update({
        "run_id": RUN_ID,
        "execution_mode": "phase44_cached_baseline_plus_incremental_live_llm",
        "source_run_id": source_summary["run_id"],
        "source_http_calls": 0,
        "predictor_slice_status": "CONFIGURED",
        "predictor_slice_path": str(PREDICTORS.relative_to(PROJECT_ROOT)),
        "cached_successful_extraction_slice_count": len(baseline_complete),
        "reused_baseline_complete_extraction_count": len(baseline_complete),
        "phase44_slice_terminal_counts": dict(sorted(slice_counts.items())),
        "phase44_1_live_retry_count": len(rejected_source_keys),
        "phase44_1_gate_replay_count": len(records),
        "phase44_slice_count": len(records),
        "phase44_source_http_calls": 0,
        "phase44_quota_blocked": bool(checkpoint.get("quota_blocked")),
        "phase44_llm_token_usage": {
            "prompt_tokens": repaired_tokens["prompt_tokens"],
            "completion_tokens": repaired_tokens["completion_tokens"],
            "reasoning_tokens": repaired_tokens["reasoning_tokens"],
            "prompt_plus_completion_tokens": repaired_tokens["prompt_tokens"] + repaired_tokens["completion_tokens"],
            "historical_schema_rejected_tokens": {
                field: sum(
                    (value.get("receipt", {}).get(field) or 0)
                    for key, value in checkpoint["processed"].items()
                    if key in rejected_source_keys
                )
                for field in ("prompt_tokens", "completion_tokens", "reasoning_tokens")
            },
            "reused_baseline_historical_tokens": historical_tokens,
        },
        "candidate_upgrade_count_before": old_candidate_upgrades,
        "candidate_upgrade_count_vs_phase4_baseline": sum(card.candidate_class in {"P", "LP"} for card in baseline_cards),
        "candidate_upgrade_count": new_candidate_upgrades,
        "candidate_upgrade_count_delta": new_candidate_upgrades - old_candidate_upgrades,
        "adopted_evidence_count_before": sum(len(card.adopted_evidence) for card in phase44_old_cards),
        "adopted_evidence_count_after": sum(len(card.adopted_evidence) for card in final_cards),
        "adopted_evidence_count_delta": sum(len(card.adopted_evidence) for card in final_cards) - sum(len(card.adopted_evidence) for card in phase44_old_cards),
        "tavtigian_candidate_class_comparison": comparison_rows,
        "phase33_gate_invariants": {"baseline": old_gate_counts, "phase44": new_gate_counts},
        "phase44_variants": comparison_rows,
        "predictor_slice_audit": {
            "status": "CONFIGURED",
            "path": str(PREDICTORS.relative_to(PROJECT_ROOT)),
            "lookup_found_count": sum(item["predictor_scores"]["found"] for item in predictor_audit.values()),
            "variant_count": len(predictor_audit),
            "variants": predictor_audit,
        },
        "phase44_vwf_gene_attribution_check": {
            "variant": "c.4103T>C",
            "source_pmid": "37466676",
            "source_pmcid": "PMC10400659",
            "source_locator": "PMC10400659 | Table 1 | row#53",
            "source_http_calls": 0,
            "verified_from_cached_xml": True,
            "gene": "VWF",
            "table_context": "Table 1 row 53 is covered by the VWF gene cell at row 52 with rowspan 18.",
        },
        "phase44_review_risk_variants": _risk_variant_report(records, checkpoint, alleles_by_hgvs, final_cards, rejected_source_keys),
        "phase44_1_five_variant_evidence_comparison": {
            variant: {
                "before": {
                    "adopted_evidence": [item.model_dump() for item in phase44_old_card_map[alleles_by_hgvs[variant].allele_key].adopted_evidence],
                    "excluded_evidence": [item.model_dump() for item in phase44_old_card_map[alleles_by_hgvs[variant].allele_key].excluded_evidence],
                },
                "after": {
                    "adopted_evidence": [item.model_dump() for item in next(card for card in final_cards if card.allele_key == alleles_by_hgvs[variant].allele_key).adopted_evidence],
                    "excluded_evidence": [item.model_dump() for item in next(card for card in final_cards if card.allele_key == alleles_by_hgvs[variant].allele_key).excluded_evidence],
                },
            }
            for variant in ("c.4079T>C", "c.4277G>C", "c.4196G>A", "c.4094T>C", "c.3835G>A")
        },
    })
    comparison = final_summary["phase44_1_five_variant_evidence_comparison"]["c.4277G>C"]["after"]
    comparison["conflicts"] = list(target_card.conflicts)
    comparison["human_review_required"] = target_card.human_review_required
    comparison["human_review_reasons"] = list(target_card.human_review_reasons)
    final_summary["receipt_status_counts"] = dict(sorted(Counter(item["status"] for item in receipts).items()))
    final_summary["final_slice_status_counts"] = dict(sorted(Counter(
        item["status"] for item in receipts
        if item.get("stage") == "EXTRACT_STRUCTURED_EVIDENCE"
    ).items()))
    _write_json(OUTPUT / "e2e_audit_summary.json", final_summary)
    _write_json(OUTPUT / "receipts.json", receipts)
    print(json.dumps({
        "output_dir": str(OUTPUT),
        "phase44_slice_terminal_counts": final_summary["phase44_slice_terminal_counts"],
        "phase44_llm_token_usage": final_summary["phase44_llm_token_usage"],
        "source_http_calls": 0,
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    _main()
