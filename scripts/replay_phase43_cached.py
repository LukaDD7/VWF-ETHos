#!/usr/bin/env python3
"""Rebuild Phase 4.3 slice coverage from shared cache without HTTP or LLM calls."""

from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

import phase43_coverage as phase43  # noqa: E402
from vwf_agent.adapters.fulltext_slicer import (  # noqa: E402
    slice_fulltext_xml_for_allele,
    slice_pubmed_abstract_xml_for_allele,
)


def replay() -> dict[str, Any]:
    output = phase43.OUTPUT
    summary_path = output / "phase43_coverage_summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    source = json.loads((phase43.RETRY2 / "e2e_audit_summary.json").read_text(encoding="utf-8"))
    range_results = json.loads((output / "epmc_range_header_check_correct_url.json").read_text(encoding="utf-8"))
    working_store = phase43.CheckpointStore(output / "state.sqlite3", shared_cache_path=phase43.SHARED_CACHE)
    pmid_to_pmcid, pmcid_to_pmid = phase43._load_cached_literature_mappings()
    range_200 = {
        row["pmcid"] for row in range_results["results"]
        if row["http_status_code"] == 200 and row["response_valid_xml"]
    }
    epmc_recovery = summary["epmc_refetch_7"]
    recovery_sources = json.loads((output / "recovery_source_results.json").read_text(encoding="utf-8"))
    ncbi_pmc_results = recovery_sources["ncbi_pmc"]
    ncbi_pmc_failed_pmcids = {
        pmcid for pmcid, result in ncbi_pmc_results.items() if result["status"] != "FETCHED_XML"
    }

    original = {row["allele_key"]: row for row in source["variants"]}
    variant_rows: list[dict[str, Any]] = []
    all_new_slices: list[dict[str, Any]] = []
    conflicts: list[dict[str, Any]] = []
    after_counts: Counter[str] = Counter()
    skipped_after: Counter[str] = Counter()

    for row in source["variants"]:
        allele = phase43._allele_from_row(row)
        allele_key = row["allele_key"]
        before = phase43._initial_category(row)
        original_status = dict(zip(row["literature_pmcids_considered"], row["fulltext_statuses"], strict=True))
        target_pmids = set(map(str, row.get("unioned_pmids", [])))
        matched: list[dict[str, Any]] = []
        conflicting: list[dict[str, Any]] = []
        new_fulltext_count = 0
        new_abstract_count = 0
        fetched_sources: set[str] = set()
        available_fulltext_pmids: set[str] = set()

        for pmcid in row.get("literature_pmcids_considered", []):
            epmc_cache = working_store.cache_get(f"epmc_fulltext_xml:{pmcid}")
            ncbi_cache = working_store.cache_get(f"ncbi_pmc_fulltext_xml:{pmcid}")
            provider: str | None = None
            xml_text: str | None = None
            if original_status[pmcid] == "FETCHED_XML" and isinstance(epmc_cache, dict):
                provider, xml_text = "europe_pmc", epmc_cache.get("xml")
            elif pmcid in range_200 and isinstance(epmc_cache, dict):
                provider, xml_text = "europe_pmc", epmc_cache.get("xml")
            elif pmcid in epmc_recovery and epmc_recovery[pmcid]["status"] == "FETCHED_XML" and isinstance(epmc_cache, dict):
                provider, xml_text = "europe_pmc", epmc_cache.get("xml")
            elif isinstance(ncbi_cache, dict):
                provider, xml_text = "ncbi_pmc", ncbi_cache.get("xml")
            if not isinstance(xml_text, str) or provider is None:
                continue

            mapped_pmids = pmcid_to_pmid.get(pmcid, set()) & target_pmids
            if not mapped_pmids:
                continue
            fetched_sources.add(f"{provider}:FULLTEXT_XML")
            available_fulltext_pmids.update(mapped_pmids)
            for pmid in sorted(mapped_pmids):
                result = slice_fulltext_xml_for_allele(
                    xml_text,
                    allele=allele,
                    pmid=pmid,
                    pmcid=pmcid,
                    source_provider=provider,
                )
                was_new = original_status[pmcid] != "FETCHED_XML"
                for hit in result.allele_matched_hits:
                    record = {
                        "variant": row["canonical_hgvs_c"],
                        "pmid": hit.pmid,
                        "pmcid": hit.pmcid,
                        "source_provider": hit.source_provider,
                        "content_scope": hit.content_scope,
                        "locator": hit.locator,
                        "matched_tokens": hit.matched_tokens,
                        "verbatim_quote": hit.verbatim_text,
                        "xml_sha256": result.xml_sha256,
                    }
                    matched.append(record)
                    if was_new:
                        all_new_slices.append(record)
                        new_fulltext_count += 1
                for hit in result.conflicting_allele_hits:
                    record = {
                        "variant": row["canonical_hgvs_c"],
                        "pmid": hit.pmid,
                        "pmcid": hit.pmcid,
                        "source_provider": hit.source_provider,
                        "content_scope": hit.content_scope,
                        "locator": hit.locator,
                        "matched_tokens": hit.matched_tokens,
                        "verbatim_quote": hit.verbatim_text,
                        "quarantine_reason": "CONFLICTING_ALLELE_DETECTED",
                    }
                    conflicting.append(record)
                    if was_new:
                        conflicts.append(record)

        eligible_abstract_pmids = set()
        for pmid in target_pmids - available_fulltext_pmids:
            mapped_pmcids = pmid_to_pmcid.get(pmid, set())
            if mapped_pmcids & ncbi_pmc_failed_pmcids:
                eligible_abstract_pmids.add(pmid)
        for pmid in sorted(eligible_abstract_pmids):
            cache = working_store.cache_get(f"pubmed_abstract_xml:{pmid}")
            if not isinstance(cache, dict) or not isinstance(cache.get("xml"), str):
                continue
            fetched_sources.add("ncbi_pubmed_abstract:ABSTRACT_ONLY")
            result = slice_pubmed_abstract_xml_for_allele(cache["xml"], allele=allele, pmid=pmid)
            pmcid_candidates = sorted(pmid_to_pmcid.get(pmid, set()))
            for hit in result.allele_matched_hits:
                record = {
                    "variant": row["canonical_hgvs_c"],
                    "pmid": pmid,
                    "pmcid": pmcid_candidates[0] if pmcid_candidates else None,
                    "source_provider": hit.source_provider,
                    "content_scope": hit.content_scope,
                    "locator": hit.locator,
                    "matched_tokens": hit.matched_tokens,
                    "verbatim_quote": hit.verbatim_text,
                    "xml_sha256": result.xml_sha256,
                }
                matched.append(record)
                all_new_slices.append(record)
                new_abstract_count += 1
            for hit in result.conflicting_allele_hits:
                record = {
                    "variant": row["canonical_hgvs_c"],
                    "pmid": pmid,
                    "pmcid": pmcid_candidates[0] if pmcid_candidates else None,
                    "source_provider": hit.source_provider,
                    "content_scope": hit.content_scope,
                    "locator": hit.locator,
                    "matched_tokens": hit.matched_tokens,
                    "verbatim_quote": hit.verbatim_text,
                    "quarantine_reason": "CONFLICTING_ALLELE_DETECTED",
                }
                conflicting.append(record)
                conflicts.append(record)

        if row.get("fulltext_conflicting_quarantined"):
            for historic_conflict in row["fulltext_conflicting_quarantined"]:
                conflicting.append({
                    "variant": row["canonical_hgvs_c"],
                    "pmid": historic_conflict.get("pmid"),
                    "pmcid": historic_conflict.get("pmcid"),
                    "source_provider": "europe_pmc",
                    "content_scope": "FULLTEXT_XML",
                    "locator": historic_conflict.get("locator"),
                    "matched_tokens": historic_conflict.get("matched_tokens", []),
                    "quarantine_reason": "CONFLICTING_ALLELE_DETECTED",
                    "historical_quarantine": True,
                })
        after = phase43._category(matched, conflicting, len(fetched_sources), before)
        after_counts[after] += 1
        was_skipped = "SKIPPED_NO_INPUT" in row.get("llm_receipt_statuses", [])
        if was_skipped:
            skipped_after[after] += 1
        variant_rows.append({
            "variant": row["canonical_hgvs_c"],
            "allele_key": allele_key,
            "was_original_skipped_no_input": was_skipped,
            "before_category": before,
            "after_category": after,
            "new_fulltext_matched_count": new_fulltext_count,
            "new_abstract_matched_count": new_abstract_count,
            "conflicting_hit_count": len(conflicting),
            "fetched_source_count": len(fetched_sources),
        })

    for counts in (after_counts, skipped_after):
        for category in ("FULLTEXT_XML_MATCHED", "ABSTRACT_ONLY_MATCHED", "CONFLICT_ONLY", "FETCHED_NO_MATCH", "STILL_UNAVAILABLE"):
            counts.setdefault(category, 0)
    skipped_count = sum("SKIPPED_NO_INPUT" in row.get("llm_receipt_statuses", []) for row in source["variants"])
    summary["coverage_after"] = {
        "variant_count": len(source["variants"]),
        "counts": dict(sorted(after_counts.items())),
        "original_skipped_no_input_count": skipped_count,
        "original_skipped_no_input_counts": dict(sorted(skipped_after.items())),
        "variants": variant_rows,
    }
    summary["new_allele_matched_slices"] = all_new_slices
    summary["conflicting_allele_quarantine_count"] = len(conflicts)
    summary["cache_replay"] = {"source_http_calls": 0, "llm_calls": 0}
    phase43._write(summary_path, summary)
    phase43._write(output / "new_allele_matched_slices.json", all_new_slices)
    phase43._write(output / "conflicting_allele_quarantine.json", conflicts)
    phase43._write(output / "cache_replay_summary.json", {
        "source_http_calls": 0,
        "llm_calls": 0,
        "range_check_200_pmcid_count": len(range_200),
        "new_allele_matched_slice_count": len(all_new_slices),
        "new_fulltext_match_slice_count": sum(item["content_scope"] == "FULLTEXT_XML" for item in all_new_slices),
        "new_abstract_match_slice_count": sum(item["content_scope"] == "ABSTRACT_ONLY" for item in all_new_slices),
        "coverage_after_counts": dict(sorted(after_counts.items())),
        "original_skipped_no_input_after_counts": dict(sorted(skipped_after.items())),
    })
    return summary


if __name__ == "__main__":
    result = replay()
    print(json.dumps({
        "coverage_after": result["coverage_after"]["counts"],
        "original_skipped_no_input_after": result["coverage_after"]["original_skipped_no_input_counts"],
        "new_allele_matched_slice_count": len(result["new_allele_matched_slices"]),
        "source_http_calls": result["source_http_calls"],
        "llm_calls": result["llm_calls"],
    }, ensure_ascii=False, indent=2))
