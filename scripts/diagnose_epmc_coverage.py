#!/usr/bin/env python3
"""Probe Europe PMC access and classify the pilot's no-input cases."""

from __future__ import annotations

import json
import socket
import threading
import time
from http.client import IncompleteRead
import urllib.error
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any
from urllib.parse import quote

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SOURCE = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_gate_replay_retry2/e2e_audit_summary.json"
OUTPUT = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase4_replay/epmc_coverage_diagnosis.json"
EUROPE_PMC_REST = "https://www.ebi.ac.uk/europepmc/webservices/rest"


class _PacedRequests:
    def __init__(self, minimum_interval_seconds: float) -> None:
        self.minimum_interval_seconds = minimum_interval_seconds
        self._lock = threading.Lock()
        self._last_request = 0.0

    def wait(self) -> None:
        with self._lock:
            delay = self.minimum_interval_seconds - (time.monotonic() - self._last_request)
            if delay > 0:
                time.sleep(delay)
            self._last_request = time.monotonic()


def classify_http_status(status: int) -> str:
    if status == 404:
        return "NOT_OPEN_ACCESS_404"
    if status == 403:
        return "FORBIDDEN_403"
    if status == 429:
        return "RATE_LIMIT_429"
    if 500 <= status <= 599:
        return "SERVER_ERROR_5XX"
    if 200 <= status <= 299:
        return "FETCHED_XML"
    return "HTTP_UNAVAILABLE"


def _is_jats_xml(prefix: bytes) -> bool:
    cleaned = prefix.lstrip().lower()
    return cleaned.startswith((b"<?xml", b"<!doctype article", b"<article"))


def probe_pmcid(
    pmcid: str,
    *,
    timeout_seconds: float = 12.0,
    pacer: _PacedRequests | None = None,
) -> dict[str, Any]:
    """Make one bounded GET to the agent's Europe PMC fullTextXML endpoint."""
    if pacer is not None:
        pacer.wait()
    url = f"{EUROPE_PMC_REST}/{quote(pmcid, safe='')}/fullTextXML"
    request = urllib.request.Request(
        url,
        headers={
            "Accept": "application/xml",
            "Range": "bytes=0-4095",
            "User-Agent": "vwf-variant-agent/0.1 (Europe PMC coverage diagnosis)",
        },
    )
    started = time.monotonic()
    try:
        with urllib.request.urlopen(request, timeout=timeout_seconds) as response:
            prefix = response.read(4096)
            status = response.status
            content_type = response.headers.get_content_type()
        classification = classify_http_status(status)
        valid_xml = _is_jats_xml(prefix)
        if classification == "FETCHED_XML" and not valid_xml:
            classification = "NON_XML_RESPONSE"
        return {
            "http_status_code": status,
            "classification": classification,
            "is_fetchable_oa_xml": classification == "FETCHED_XML" and valid_xml,
            "content_type": content_type,
            "response_prefix_valid_xml": valid_xml,
            "elapsed_seconds": round(time.monotonic() - started, 3),
            "error_type": None,
        }
    except urllib.error.HTTPError as error:
        status = error.code
        error.close()
        return {
            "http_status_code": status,
            "classification": classify_http_status(status),
            "is_fetchable_oa_xml": False,
            "content_type": None,
            "response_prefix_valid_xml": False,
            "elapsed_seconds": round(time.monotonic() - started, 3),
            "error_type": "HTTPError",
        }
    except (TimeoutError, socket.timeout, ConnectionError, IncompleteRead, urllib.error.URLError) as error:
        reason = "TIMEOUT" if isinstance(error, (TimeoutError, socket.timeout)) else "NETWORK_ERROR"
        return {
            "http_status_code": None,
            "classification": "TIMEOUT_OR_NETWORK",
            "is_fetchable_oa_xml": False,
            "content_type": None,
            "response_prefix_valid_xml": False,
            "elapsed_seconds": round(time.monotonic() - started, 3),
            "error_type": reason,
        }


def _skipped_no_input_distribution(
    variants: list[dict[str, Any]],
    per_pmcid: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    skipped = [variant for variant in variants if "SKIPPED_NO_INPUT" in variant.get("llm_receipt_statuses", [])]
    counts: Counter[str] = Counter()
    details: list[dict[str, Any]] = []
    for variant in skipped:
        pmcids = variant.get("literature_pmcids_considered", [])
        statuses = variant.get("fulltext_statuses", [])
        if len(pmcids) != len(statuses):
            raise ValueError(f"PMCID and fetch-status arrays do not align: {variant.get('allele_key')}")
        pairs = list(zip(pmcids, statuses, strict=True))
        resolved = [
            "FETCHED_XML" if historical_status == "FETCHED_XML" else per_pmcid[pmcid]["classification"]
            for pmcid, historical_status in pairs
        ]
        failed = [status for status in resolved if status != "FETCHED_XML"]
        fetched_count = sum(status == "FETCHED_XML" for status in resolved)
        if not pairs:
            reason = "NO_PMCID"
        elif not fetched_count and failed and all(status == "NOT_OPEN_ACCESS_404" for status in failed):
            reason = "PURE_NOT_OPEN_ACCESS_404"
        elif not fetched_count and any(status in {"TIMEOUT_OR_NETWORK", "SERVER_ERROR_5XX"} for status in failed):
            reason = "CONTAINS_NETWORK_TIMEOUT_OR_5XX"
        elif not fetched_count and failed and all(status == "FORBIDDEN_403" for status in failed):
            reason = "PURE_FORBIDDEN_403"
        elif not fetched_count and failed and all(status == "RATE_LIMIT_429" for status in failed):
            reason = "PURE_RATE_LIMIT_429"
        elif fetched_count and failed:
            reason = "MIXED_FETCHED_XML_AND_FAILED_PMCIDS_NO_MATCHED_INPUT"
        elif fetched_count:
            reason = "FETCHED_XML_NO_MATCHED_INPUT"
        elif failed:
            reason = "OTHER_FETCH_FAILURE"
        else:
            reason = "NO_PMCID"
        counts[reason] += 1
        details.append(
            {
                "allele_key": variant["allele_key"],
                "canonical_hgvs_c": variant["canonical_hgvs_c"],
                "reason": reason,
                "pmcid_count": len(pairs),
                "fetched_xml_count": fetched_count,
                "failed_probe_classifications": failed,
            }
        )
    return {"variant_count": len(skipped), "counts": dict(sorted(counts.items())), "variants": details}


def build_diagnosis(summary: dict[str, Any], probes: dict[str, dict[str, Any]]) -> dict[str, Any]:
    occurrences: dict[str, Counter[str]] = defaultdict(Counter)
    for variant in summary["variants"]:
        for pmcid, status in zip(
            variant.get("literature_pmcids_considered", []),
            variant.get("fulltext_statuses", []),
            strict=True,
        ):
            occurrences[pmcid][status] += 1
    http_counts = Counter(
        str(probe["http_status_code"]) if probe["http_status_code"] is not None else "NO_HTTP_RESPONSE"
        for probe in probes.values()
    )
    cause_counts = Counter(probe["classification"] for probe in probes.values())
    http_counts.update({status: 0 for status in ("403", "404", "429")})
    cause_counts.update({
        cause: 0
        for cause in ("NOT_OPEN_ACCESS_404", "FORBIDDEN_403", "RATE_LIMIT_429")
    })
    skipped_reasons = _skipped_no_input_distribution(summary["variants"], probes)
    requested_reason_counts: Counter[str] = Counter()
    for variant in skipped_reasons["variants"]:
        if variant["reason"] == "NO_PMCID":
            requested_reason_counts["NO_PMCID"] += 1
        elif variant["reason"] == "PURE_NOT_OPEN_ACCESS_404":
            requested_reason_counts["PURE_NOT_OPEN_ACCESS_404"] += 1
        elif any(
            status in {"TIMEOUT_OR_NETWORK", "SERVER_ERROR_5XX"}
            for status in variant["failed_probe_classifications"]
        ):
            requested_reason_counts["CONTAINS_NETWORK_TIMEOUT_OR_5XX"] += 1
        else:
            requested_reason_counts["FETCHABLE_OA_XML_NO_MATCHED_INPUT"] += 1
    return {
        "source_summary": str(SOURCE.relative_to(PROJECT_ROOT)),
        "probe_endpoint": f"{EUROPE_PMC_REST}/{{PMCID}}/fullTextXML",
        "request_method": "GET",
        "request_timeout_seconds": 12.0,
        "request_headers": {"Accept": "application/xml", "Range": "bytes=0-4095"},
        "unique_pmcid_count_with_historical_http_unavailable": len(probes),
        "pmcid_probe_counts_by_http_status": dict(sorted(http_counts.items())),
        "pmcid_probe_counts_by_classification": dict(sorted(cause_counts.items())),
        "fetchable_oa_xml_pmcid_count": sum(probe["is_fetchable_oa_xml"] for probe in probes.values()),
        "pmcids": [
            {
                "pmcid": pmcid,
                "historical_fetch_status_counts": dict(sorted(occurrences[pmcid].items())),
                **probes[pmcid],
            }
            for pmcid in sorted(probes)
        ],
        "skipped_no_input_reason_distribution": {
            **skipped_reasons,
            "requested_rollup_counts": {
                "PURE_NOT_OPEN_ACCESS_404": requested_reason_counts.get("PURE_NOT_OPEN_ACCESS_404", 0),
                "CONTAINS_NETWORK_TIMEOUT_OR_5XX": requested_reason_counts.get(
                    "CONTAINS_NETWORK_TIMEOUT_OR_5XX", 0
                ),
                "NO_PMCID": requested_reason_counts.get("NO_PMCID", 0),
                "FETCHABLE_OA_XML_NO_MATCHED_INPUT": requested_reason_counts.get(
                    "FETCHABLE_OA_XML_NO_MATCHED_INPUT", 0
                ),
            },
        },
        "source_http_calls": len(probes),
        "llm_calls": 0,
    }


def main() -> None:
    summary = json.loads(SOURCE.read_text(encoding="utf-8"))
    failed_pmcids = sorted(
        {
            pmcid
            for variant in summary["variants"]
            for pmcid, status in zip(
                variant.get("literature_pmcids_considered", []),
                variant.get("fulltext_statuses", []),
                strict=True,
            )
            if status == "HTTP_UNAVAILABLE"
        }
    )
    pacer = _PacedRequests(minimum_interval_seconds=0.35)
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(max_workers=5) as executor:
        results = list(executor.map(lambda pmcid: (pmcid, probe_pmcid(pmcid, pacer=pacer)), failed_pmcids))
    diagnosis = build_diagnosis(summary, dict(results))
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(diagnosis, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    fields = (
        "unique_pmcid_count_with_historical_http_unavailable",
        "pmcid_probe_counts_by_http_status",
        "pmcid_probe_counts_by_classification",
        "fetchable_oa_xml_pmcid_count",
        "skipped_no_input_reason_distribution",
        "source_http_calls",
        "llm_calls",
    )
    print(json.dumps({field: diagnosis[field] for field in fields}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
