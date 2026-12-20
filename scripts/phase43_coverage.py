#!/usr/bin/env python3
"""Restore Phase 4.3 literature coverage without invoking an LLM."""

from __future__ import annotations

import json
import socket
import sys
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.parse import quote

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from vwf_agent.adapters.coverage_recovery import (  # noqa: E402
    fallback_allowed,
    fetch_ncbi_pmc_fulltext,
    fetch_pubmed_abstract_xml,
)
from vwf_agent.adapters.fulltext_slicer import (  # noqa: E402
    fetch_epmc_fulltext_xml,
    slice_fulltext_xml_for_allele,
    slice_pubmed_abstract_xml_for_allele,
)
from vwf_agent.normalize import normalize_allele  # noqa: E402
from vwf_agent.schemas import NormalizedAllele  # noqa: E402
from vwf_agent.store import CheckpointStore, sha256_bytes  # noqa: E402

RETRY2 = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_gate_replay_retry2"
DIAGNOSIS = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase4_replay/epmc_coverage_diagnosis.json"
OUTPUT = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase43_coverage"
SHARED_CACHE = PROJECT_ROOT / "data/cache/vwf_source_cache.sqlite3"
REFETCH_PMCIDS = (
    "PMC3967998",
    "PMC7545940",
    "PMC8178691",
    "PMC8833252",
    "PMC9014310",
    "PMC9291976",
    "PMC9299039",
)
USER_AGENT = "vwf-variant-agent/0.1 (vwf-agent@research.local)"
NCBI_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ENDPOINTS = ("epmc_range_check", "epmc_refetch_7", "ncbi_pmc", "ncbi_pubmed")


class RequestCounts:
    """Count actual urllib requests by the active endpoint operation."""

    def __init__(self) -> None:
        self.counts = Counter({name: 0 for name in ENDPOINTS})
        self.active_endpoint: str | None = None
        self.original = urllib.request.urlopen

    def install(self) -> None:
        def counted(*args: Any, **kwargs: Any) -> Any:
            if self.active_endpoint is not None:
                self.counts[self.active_endpoint] += 1
            return self.original(*args, **kwargs)

        urllib.request.urlopen = counted


class RequestPacer:
    def __init__(self, interval_seconds: float = 0.4) -> None:
        self.interval_seconds = interval_seconds
        self.last_started = 0.0

    def wait(self) -> None:
        delay = self.interval_seconds - (time.monotonic() - self.last_started)
        if delay > 0:
            time.sleep(delay)
        self.last_started = time.monotonic()


def _write(path: Path, payload: Any) -> None:
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _valid_xml(data: bytes) -> tuple[str | None, str | None]:
    try:
        text = data.decode("utf-8", errors="replace")
        ET.fromstring(text)
        return text, None
    except (UnicodeError, ET.ParseError) as error:
        return None, f"{type(error).__name__}: {str(error)[:200]}"


def check_without_range(pmcid: str, store: CheckpointStore) -> dict[str, Any]:
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{quote(pmcid, safe='')}/fullTextXML"
    request = urllib.request.Request(url, headers={"Accept": "application/xml", "User-Agent": USER_AGENT})
    started = time.monotonic()
    http_status: int | None = None
    error_code: str | None = None
    xml_text: str | None = None
    try:
        with urllib.request.urlopen(request, timeout=15.0) as response:
            http_status = response.status
            data = response.read(5_000_001)
            if len(data) > 5_000_000:
                error_code = "XML_TOO_LARGE"
            else:
                xml_text, error_code = _valid_xml(data)
    except urllib.error.HTTPError as error:
        http_status = error.code
        error_code = f"HTTP_{error.code}"
        error.close()
    except (TimeoutError, socket.timeout) as error:
        error_code = f"TIMEOUT: {type(error).__name__}"
    except (ConnectionError, urllib.error.URLError, OSError) as error:
        error_code = f"NETWORK_ERROR: {type(error).__name__}"
    elapsed = round(time.monotonic() - started, 3)
    if http_status == 200 and xml_text is not None:
        store.cache_put(
            f"epmc_fulltext_xml:{pmcid}",
            "epmc_fulltext_xml",
            {"xml": xml_text, "fetch_attempts": 1, "phase43_range_header_check": True},
        )
    return {
        "pmcid": pmcid,
        "http_status_code": http_status,
        "response_valid_xml": xml_text is not None,
        "classification": "FETCHED_XML" if http_status == 200 and xml_text is not None else error_code,
        "elapsed_seconds": elapsed,
        "range_header_sent": False,
        "max_bytes": 5_000_000,
        "timeout_seconds": 15.0,
    }


def _load_cached_literature_mappings() -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    import sqlite3

    pmid_to_pmcid: dict[str, set[str]] = defaultdict(set)
    pmcid_to_pmid: dict[str, set[str]] = defaultdict(set)
    with sqlite3.connect(SHARED_CACHE.resolve().as_uri() + "?mode=ro", uri=True) as connection:
        rows = connection.execute(
            "SELECT response_json FROM api_cache WHERE source IN ('europe_pmc', 'europe_pmc_pmid')"
        ).fetchall()
    for (raw_payload,) in rows:
        try:
            payload = json.loads(raw_payload)
        except (TypeError, json.JSONDecodeError):
            continue
        for record in payload.get("resultList", {}).get("result", []):
            pmid = str(record.get("pmid") or record.get("id") or "").strip()
            pmcid = record.get("pmcid")
            if not pmcid:
                ids = record.get("fullTextIdList", {}).get("fullTextId", [])
                pmcid = ids[0] if ids else None
            if pmid and pmcid:
                pmid_to_pmcid[pmid].add(str(pmcid))
                pmcid_to_pmid[str(pmcid)].add(pmid)
    return pmid_to_pmcid, pmcid_to_pmid


def _allele_from_row(row: dict[str, Any]) -> NormalizedAllele:
    coords = row["clinvar_grch38_coordinates"]
    return normalize_allele(
        raw_hgvs_c=row.get("canonical_hgvs_c"),
        raw_hgvs_p=row.get("canonical_hgvs_p"),
        grch38_chrom=str(coords["chrom"]),
        grch38_pos=int(coords["pos"]),
        grch38_ref=str(coords["ref"]),
        grch38_alt=str(coords["alt"]),
        rsid=row.get("rsid"),
    )


def _initial_category(row: dict[str, Any]) -> str:
    if row.get("fulltext_allele_matched_count", 0) > 0:
        return "FULLTEXT_XML_MATCHED"
    if row.get("fulltext_conflicting_quarantined_count", 0) > 0:
        return "CONFLICT_ONLY"
    if "FETCHED_XML" in row.get("fulltext_statuses", []):
        return "FETCHED_NO_MATCH"
    return "STILL_UNAVAILABLE"


def _category(
    matched: list[dict[str, Any]],
    conflicts: list[dict[str, Any]],
    fetched_count: int,
    before: str,
) -> str:
    if any(item["content_scope"] == "FULLTEXT_XML" for item in matched):
        return "FULLTEXT_XML_MATCHED"
    if any(item["content_scope"] == "ABSTRACT_ONLY" for item in matched):
        return "ABSTRACT_ONLY_MATCHED"
    if conflicts and not matched:
        return "CONFLICT_ONLY"
    if fetched_count or before == "FETCHED_NO_MATCH":
        return "FETCHED_NO_MATCH"
    return "STILL_UNAVAILABLE"


def run() -> dict[str, Any]:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    if any(OUTPUT.iterdir()):
        raise FileExistsError(f"Phase 4.3 output directory is not empty: {OUTPUT}")
    source = json.loads((RETRY2 / "e2e_audit_summary.json").read_text(encoding="utf-8"))
    diagnosis = json.loads(DIAGNOSIS.read_text(encoding="utf-8"))
    variants = source["variants"]
    if len(variants) != 50:
        raise ValueError(f"Expected 50 retry2 variants, got {len(variants)}")
    store = CheckpointStore(OUTPUT / "state.sqlite3", shared_cache_path=SHARED_CACHE)
    counters = RequestCounts()
    counters.install()
    pacer = RequestPacer(0.4)

    server_errors = sorted(
        item["pmcid"] for item in diagnosis["pmcids"] if item["classification"] == "SERVER_ERROR_5XX"
    )
    if len(server_errors) != 16:
        raise ValueError(f"Expected 16 historical 5xx PMCID values, got {len(server_errors)}")
    range_results: list[dict[str, Any]] = []
    for pmcid in server_errors:
        counters.active_endpoint = "epmc_range_check"
        range_results.append(check_without_range(pmcid, store))

    epmc_recovery: dict[str, dict[str, Any]] = {}
    for pmcid in REFETCH_PMCIDS:
        counters.active_endpoint = "epmc_refetch_7"
        xml, status, error = fetch_epmc_fulltext_xml(
            pmcid,
            store=store,
            online=True,
            timeout_seconds=20.0,
            max_attempts=2,
            max_bytes=5_000_000,
        )
        epmc_recovery[pmcid] = {
            "status": status,
            "from_cache": False,
            "error": error,
            "xml_sha256": sha256_bytes(xml.encode("utf-8")) if xml is not None else None,
        }

    pmid_to_pmcid, pmcid_to_pmid = _load_cached_literature_mappings()
    initial_pmcid_status = {
        item["pmcid"]: item["classification"] for item in diagnosis["pmcids"]
    }
    failed_pmcids = {
        pmcid for pmcid, status in initial_pmcid_status.items()
        if fallback_allowed(status)
    }
    range_recovered_pmcids = {
        item["pmcid"]
        for item in range_results
        if item["http_status_code"] == 200 and item["response_valid_xml"]
    }
    failed_pmcids.difference_update(range_recovered_pmcids)
    failed_pmcids.update(
        pmcid for pmcid, result in epmc_recovery.items() if fallback_allowed(result["status"])
    )
    ncbi_pmc_results: dict[str, dict[str, Any]] = {}
    for pmcid in sorted(failed_pmcids):
        key = f"ncbi_pmc_fulltext_xml:{pmcid}"
        from_cache = store.cache_get(key) is not None
        if not from_cache:
            pacer.wait()
            counters.active_endpoint = "ncbi_pmc"
        xml, status, error, was_cached = fetch_ncbi_pmc_fulltext(
            pmcid, store=store, online=True, timeout_seconds=20.0, max_bytes=5_000_000
        )
        ncbi_pmc_results[pmcid] = {
            "status": status,
            "from_cache": was_cached,
            "error": error,
            "xml_sha256": sha256_bytes(xml.encode("utf-8")) if xml is not None else None,
        }

    before_by_allele = {row["allele_key"]: _initial_category(row) for row in variants}
    historical_pmcid_status: dict[tuple[str, str], str] = {}
    for row in variants:
        for pmcid, status in zip(row.get("literature_pmcids_considered", []), row.get("fulltext_statuses", []), strict=True):
            historical_pmcid_status[(row["allele_key"], pmcid)] = status

    missing_pubmed_pmids: set[str] = set()
    ncbi_pmc_failures = {
        pmcid for pmcid, result in ncbi_pmc_results.items()
        if result["status"] != "FETCHED_XML"
    }
    for row in variants:
        unioned_pmids = set(map(str, row.get("unioned_pmids", [])))
        linked_failed_pmids: set[str] = set()
        for pmcid, historical_status in zip(
            row.get("literature_pmcids_considered", []),
            row.get("fulltext_statuses", []),
            strict=True,
        ):
            epmc_status = initial_pmcid_status.get(pmcid, historical_status)
            if not fallback_allowed(epmc_status) or pmcid not in ncbi_pmc_failures:
                continue
            linked_failed_pmids.update(pmcid_to_pmid.get(pmcid, set()) & unioned_pmids)
        missing_pubmed_pmids.update(linked_failed_pmids)

    pubmed_results: dict[str, dict[str, Any]] = {}
    for pmid in sorted(missing_pubmed_pmids):
        key = f"pubmed_abstract_xml:{pmid}"
        from_cache = store.cache_get(key) is not None
        if not from_cache:
            pacer.wait()
            counters.active_endpoint = "ncbi_pubmed"
        xml, status, error, was_cached = fetch_pubmed_abstract_xml(
            pmid, store=store, online=True, timeout_seconds=20.0, max_bytes=5_000_000
        )
        pubmed_results[pmid] = {
            "status": status,
            "from_cache": was_cached,
            "error": error,
            "xml_sha256": sha256_bytes(xml.encode("utf-8")) if xml is not None else None,
        }

    counters.active_endpoint = None
    before_counts: Counter[str] = Counter(before_by_allele.values())
    after_by_allele: dict[str, str] = {}
    variant_rows: list[dict[str, Any]] = []
    added_slices: list[dict[str, Any]] = []
    conflict_rows: list[dict[str, Any]] = []
    source_results: list[dict[str, Any]] = []

    for row in variants:
        allele = _allele_from_row(row)
        allele_key = row["allele_key"]
        before = before_by_allele[allele_key]
        matched: list[dict[str, Any]] = []
        conflicts: list[dict[str, Any]] = []
        fetched_count = 0
        old_pmids = set(map(str, row.get("unioned_pmids", [])))
        pmcid_list = row.get("literature_pmcids_considered", [])
        pmcid_statuses = row.get("fulltext_statuses", [])
        pmcid_rows = list(zip(pmcid_list, pmcid_statuses, strict=True))

        available_fulltexts: dict[str, tuple[str, str, set[str]]] = {}
        for pmcid, old_status in pmcid_rows:
            xml_text: str | None = None
            provider = "europe_pmc"
            if old_status == "FETCHED_XML":
                cache = store.cache_get(f"epmc_fulltext_xml:{pmcid}")
                if isinstance(cache, dict):
                    xml_text = cache.get("xml")
            elif pmcid in epmc_recovery and epmc_recovery[pmcid]["status"] == "FETCHED_XML":
                cache = store.cache_get(f"epmc_fulltext_xml:{pmcid}")
                xml_text = cache.get("xml") if isinstance(cache, dict) else None
            elif pmcid in ncbi_pmc_results and ncbi_pmc_results[pmcid]["status"] == "FETCHED_XML":
                cache = store.cache_get(f"ncbi_pmc_fulltext_xml:{pmcid}")
                xml_text = cache.get("xml") if isinstance(cache, dict) else None
                provider = "ncbi_pmc"
            if isinstance(xml_text, str):
                pmids = pmcid_to_pmid.get(pmcid, set()) & old_pmids
                available_fulltexts[pmcid] = (xml_text, provider, pmids)

        for pmcid, (xml_text, provider, pmids) in available_fulltexts.items():
            fetched_count += 1
            for pmid in sorted(pmids) or [""]:
                slice_result = slice_fulltext_xml_for_allele(
                    xml_text,
                    allele=allele,
                    pmid=pmid,
                    pmcid=pmcid,
                    source_provider=provider,
                )
                for hit in slice_result.allele_matched_hits:
                    payload = {
                        "variant": row["canonical_hgvs_c"],
                        "pmid": hit.pmid or None,
                        "pmcid": hit.pmcid,
                        "source_provider": hit.source_provider,
                        "content_scope": hit.content_scope,
                        "locator": hit.locator,
                        "matched_tokens": hit.matched_tokens,
                        "verbatim_quote": hit.verbatim_text,
                        "xml_sha256": slice_result.xml_sha256,
                    }
                    matched.append(payload)
                    if provider != "europe_pmc" or pmcid in epmc_recovery:
                        added_slices.append(payload)
                for hit in slice_result.conflicting_allele_hits:
                    conflicts.append({
                        "variant": row["canonical_hgvs_c"],
                        "pmid": hit.pmid or None,
                        "pmcid": hit.pmcid,
                        "source_provider": hit.source_provider,
                        "content_scope": hit.content_scope,
                        "locator": hit.locator,
                        "matched_tokens": hit.matched_tokens,
                        "verbatim_quote": hit.verbatim_text,
                        "quarantine_reason": "CONFLICTING_ALLELE_DETECTED",
                    })

        fetched_fulltext_pmids = {
            pmid for _, _, pmids in available_fulltexts.values() for pmid in pmids if pmid
        }
        for pmid in sorted(old_pmids & set(pubmed_results)):
            if pmid in fetched_fulltext_pmids:
                continue
            cache = store.cache_get(f"pubmed_abstract_xml:{pmid}")
            xml_text = cache.get("xml") if isinstance(cache, dict) else None
            if not isinstance(xml_text, str):
                continue
            abstract_result = slice_pubmed_abstract_xml_for_allele(xml_text, allele=allele, pmid=pmid)
            fetched_count += 1
            for hit in abstract_result.allele_matched_hits:
                payload = {
                    "variant": row["canonical_hgvs_c"],
                    "pmid": pmid,
                    "pmcid": next(iter(sorted(pmid_to_pmcid.get(pmid, set()))), None),
                    "source_provider": hit.source_provider,
                    "content_scope": hit.content_scope,
                    "locator": hit.locator,
                    "matched_tokens": hit.matched_tokens,
                    "verbatim_quote": hit.verbatim_text,
                    "xml_sha256": abstract_result.xml_sha256,
                }
                matched.append(payload)
                added_slices.append(payload)
            for hit in abstract_result.conflicting_allele_hits:
                conflicts.append({
                    "variant": row["canonical_hgvs_c"],
                    "pmid": pmid,
                    "pmcid": next(iter(sorted(pmid_to_pmcid.get(pmid, set()))), None),
                    "source_provider": hit.source_provider,
                    "content_scope": hit.content_scope,
                    "locator": hit.locator,
                    "matched_tokens": hit.matched_tokens,
                    "verbatim_quote": hit.verbatim_text,
                    "quarantine_reason": "CONFLICTING_ALLELE_DETECTED",
                })

        after = _category(matched, conflicts, fetched_count, before)
        after_by_allele[allele_key] = after
        conflict_rows.extend(conflicts)
        variant_rows.append({
            "variant": row["canonical_hgvs_c"],
            "allele_key": allele_key,
            "was_original_skipped_no_input": "SKIPPED_NO_INPUT" in row.get("llm_receipt_statuses", []),
            "before_category": before,
            "after_category": after,
            "new_fulltext_matched_count": sum(hit["content_scope"] == "FULLTEXT_XML" for hit in matched),
            "new_abstract_matched_count": sum(hit["content_scope"] == "ABSTRACT_ONLY" for hit in matched),
            "conflicting_hit_count": len(conflicts),
            "fetched_source_count": fetched_count,
        })

    after_counts: Counter[str] = Counter(after_by_allele.values())
    skipped_keys = {row["allele_key"] for row in variants if "SKIPPED_NO_INPUT" in row.get("llm_receipt_statuses", [])}
    skipped_before = Counter(before_by_allele[key] for key in skipped_keys)
    skipped_after = Counter(after_by_allele[key] for key in skipped_keys)
    for counts in (before_counts, after_counts, skipped_before, skipped_after):
        for category in (
            "FULLTEXT_XML_MATCHED", "ABSTRACT_ONLY_MATCHED", "CONFLICT_ONLY", "FETCHED_NO_MATCH", "STILL_UNAVAILABLE"
        ):
            counts.setdefault(category, 0)

    range_200 = [item["pmcid"] for item in range_results if item["http_status_code"] == 200 and item["response_valid_xml"]]
    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "source_summary": str((RETRY2 / "e2e_audit_summary.json").relative_to(PROJECT_ROOT)),
        "llm_calls": 0,
        "source_http_calls": sum(counters.counts.values()),
        "endpoint_http_request_counts": {key: counters.counts[key] for key in ENDPOINTS},
        "coverage_before": {
            "variant_count": len(variants),
            "counts": dict(sorted(before_counts.items())),
            "original_skipped_no_input_count": len(skipped_keys),
            "original_skipped_no_input_counts": dict(sorted(skipped_before.items())),
            "variants": [
                {"variant": row["canonical_hgvs_c"], "allele_key": row["allele_key"], "category": before_by_allele[row["allele_key"]]}
                for row in variants
            ],
        },
        "coverage_after": {
            "variant_count": len(variants),
            "counts": dict(sorted(after_counts.items())),
            "original_skipped_no_input_count": len(skipped_keys),
            "original_skipped_no_input_counts": dict(sorted(skipped_after.items())),
            "variants": variant_rows,
        },
        "new_allele_matched_slices": added_slices,
        "conflicting_allele_quarantine_count": len(conflict_rows),
        "conflict_isolation": "CONFLICTING_ALLELE_DETECTED items are recorded separately and excluded from ALLELE_MATCHED slices",
        "epmc_range_header_check": {
            "tested_pmcid_count": len(range_results),
            "server_error_5xx_to_200_count": len(range_200),
            "returned_valid_200_pmcids": range_200,
            "results_path": "epmc_range_header_check.json",
        },
        "epmc_refetch_7": epmc_recovery,
        "ncbi_pmc_result_counts": dict(sorted(Counter(result["status"] for result in ncbi_pmc_results.values()).items())),
        "ncbi_pubmed_result_counts": dict(sorted(Counter(result["status"] for result in pubmed_results.values()).items())),
        "ncbi_pmc_attempted_pmcids": sorted(ncbi_pmc_results),
        "ncbi_pubmed_attempted_pmids": sorted(pubmed_results),
        "failed_pmcid_count_eligible_for_ncbi": len(failed_pmcids),
        "range_recovered_pmcids_excluded_from_ncbi_fallback": sorted(range_recovered_pmcids),
        "distinct_pmids_considered_for_abstract": len(missing_pubmed_pmids),
        "cache_path": str(SHARED_CACHE.relative_to(PROJECT_ROOT)),
    }
    _write(OUTPUT / "phase43_coverage_summary.json", summary)
    _write(OUTPUT / "epmc_range_header_check.json", {
        "endpoint": "Europe PMC fullTextXML",
        "request_method": "GET",
        "range_header_sent": False,
        "user_agent": USER_AGENT,
        "timeout_seconds": 15.0,
        "max_attempts": 1,
        "max_bytes": 5_000_000,
        "server_error_5xx_count": len(server_errors),
        "converted_to_valid_200_count": len(range_200),
        "results": range_results,
    })
    _write(OUTPUT / "new_allele_matched_slices.json", added_slices)
    _write(OUTPUT / "conflicting_allele_quarantine.json", conflict_rows)
    _write(OUTPUT / "recovery_source_results.json", {
        "epmc_refetch_7": epmc_recovery,
        "ncbi_pmc": ncbi_pmc_results,
        "ncbi_pubmed": pubmed_results,
        "http_request_counts": dict(counters.counts),
        "llm_calls": 0,
    })
    return summary


if __name__ == "__main__":
    result = run()
    print(json.dumps({
        "output_dir": str(OUTPUT),
        "source_http_calls": result["source_http_calls"],
        "endpoint_http_request_counts": result["endpoint_http_request_counts"],
        "coverage_before": result["coverage_before"]["counts"],
        "coverage_after": result["coverage_after"]["counts"],
        "new_allele_matched_slice_count": len(result["new_allele_matched_slices"]),
    }, ensure_ascii=False, indent=2))
