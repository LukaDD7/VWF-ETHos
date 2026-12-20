"""Europe PMC JATS fullTextXML fetcher & allele-anchored paragraph/table slicer.

Purpose:
- Many VWF/VWD variants (especially in cohort papers & panels) appear only in
  body tables or Results paragraphs, not in abstracts.
- Fetches `/{PMCID}/fullTextXML` from Europe PMC with SQLite caching.
- Parses JATS XML `<p>` paragraphs and `<table-wrap>` `<tr>` rows with exact
  locators (PMCID + section/table label + row/paragraph index).
- Classifies every hit with `classify_allele_hit()` so conflicting alleles under
  the same rsID (e.g. c.3797C>A vs c.3797C>T) are quarantined rather than mixed.
"""

from __future__ import annotations

import random
import socket
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from http.client import IncompleteRead
from typing import Literal, get_args

from pydantic import Field

from ..schemas import EvidenceItem, NormalizedAllele, Wire
from ..store import CheckpointStore, sha256_bytes
from .query_contract import AlleleMatchVerdict, classify_allele_hit

EUROPE_PMC_REST = "https://www.ebi.ac.uk/europepmc/webservices/rest"

FullTextFetchFailure = Literal[
    "NOT_OPEN_ACCESS_404", "FORBIDDEN_403", "RATE_LIMIT_429", "SERVER_ERROR_5XX",
    "TIMEOUT_OR_NETWORK", "XML_TOO_LARGE", "HTTP_UNAVAILABLE",
]
FullTextFetchStatus = Literal[FullTextFetchFailure, "FETCHED_XML", "NO_PMCID", "PARSE_ERROR", "DRY_RUN"]
EvidenceSourceProvider = Literal["europe_pmc", "ncbi_pmc", "ncbi_pubmed_abstract"]
EvidenceContentScope = Literal["FULLTEXT_XML", "ABSTRACT_ONLY"]
FULLTEXT_FETCH_FAILURES = frozenset(get_args(FullTextFetchFailure))


class _XMLTooLarge(ValueError):
    pass


def classify_epmc_http_status(status: int) -> FullTextFetchFailure:
    if status == 404:
        return "NOT_OPEN_ACCESS_404"
    if status == 403:
        return "FORBIDDEN_403"
    if status == 429:
        return "RATE_LIMIT_429"
    if 500 <= status <= 599:
        return "SERVER_ERROR_5XX"
    return "HTTP_UNAVAILABLE"


def classify_epmc_fetch_error(error: Exception) -> FullTextFetchFailure:
    # HTTPError is a URLError subclass, so handle HTTP responses first.
    if isinstance(error, urllib.error.HTTPError):
        return classify_epmc_http_status(error.code)
    if isinstance(error, (socket.timeout, ConnectionError, IncompleteRead, urllib.error.URLError)):
        return "TIMEOUT_OR_NETWORK"
    if isinstance(error, _XMLTooLarge):
        return "XML_TOO_LARGE"
    return "HTTP_UNAVAILABLE"


class FullTextHit(Wire):
    pmid: str
    pmcid: str | None = None
    source_provider: EvidenceSourceProvider = "europe_pmc"
    content_scope: EvidenceContentScope = "FULLTEXT_XML"
    allele_key: str
    section_type: Literal["PARAGRAPH", "TABLE_ROW"]
    locator: str
    matched_tokens: list[str]
    allele_match_verdict: AlleleMatchVerdict
    verbatim_text: str
    # Internal provenance, excluding the column header supplied as extractor context.
    table_row_text: str | None = Field(default=None, exclude=True)


class FullTextSliceResult(Wire):
    pmid: str
    pmcid: str | None = None
    source_provider: EvidenceSourceProvider = "europe_pmc"
    content_scope: EvidenceContentScope = "FULLTEXT_XML"
    allele_key: str
    fetch_status: FullTextFetchStatus
    xml_sha256: str | None = None
    allele_matched_hits: list[FullTextHit] = []
    conflicting_allele_hits: list[FullTextHit] = []
    error_message: str | None = None


def _clean_elem_text(el: ET.Element) -> str:
    return " ".join(" ".join(el.itertext()).split())


def _strip_ns(tag: str) -> str:
    return tag.rsplit("}", 1)[-1] if "}" in tag else tag


def fetch_epmc_fulltext_xml(
    pmcid: str,
    *,
    store: CheckpointStore | None = None,
    online: bool = False,
    timeout_seconds: float = 12.0,
    max_bytes: int = 5_000_000,
    max_attempts: int = 3,
    base_backoff_seconds: float = 0.25,
) -> tuple[str | None, FullTextFetchStatus, str | None]:
    """Fetch JATS fullTextXML with bounded retry, a hard read deadline, and caching.

    Returns `(xml_text_or_none, status, error_message)`.
    """
    if max_attempts < 1:
        raise ValueError("max_attempts must be at least 1")
    if max_bytes < 1:
        raise ValueError("max_bytes must be at least 1")
    pmcid_clean = pmcid.strip()
    if not pmcid_clean:
        return None, "NO_PMCID", None
    cache_key = f"epmc_fulltext_xml:{pmcid_clean}"
    if store is not None:
        cached = store.cache_get(cache_key)
        if cached is not None and isinstance(cached.get("xml"), str):
            return cached["xml"], "FETCHED_XML", None

    if not online:
        return None, "DRY_RUN", None

    url = f"{EUROPE_PMC_REST}/{pmcid_clean}/fullTextXML"
    for attempt in range(1, max_attempts + 1):
        req = urllib.request.Request(
            url,
            headers={"User-Agent": "vwf-variant-agent/0.1 (vwf-agent@research.local)"},
        )
        deadline = time.monotonic() + timeout_seconds
        try:
            with urllib.request.urlopen(req, timeout=timeout_seconds) as resp:
                chunks: list[bytes] = []
                total = 0
                while True:
                    if time.monotonic() > deadline:
                        raise TimeoutError(
                            f"Read deadline exceeded ({timeout_seconds}s) for {pmcid_clean}"
                        )
                    chunk = resp.read(min(65536, max_bytes - total + 1))
                    if not chunk:
                        break
                    chunks.append(chunk)
                    total += len(chunk)
                    if total > max_bytes:
                        raise _XMLTooLarge(
                            f"XML exceeded max_bytes ({max_bytes}) for {pmcid_clean}"
                        )
                xml_text = b"".join(chunks).decode("utf-8", errors="replace")
            if store is not None:
                store.cache_put(
                    cache_key,
                    "epmc_fulltext_xml",
                    {"xml": xml_text, "fetch_attempts": attempt},
                )
            return xml_text, "FETCHED_XML", None
        except Exception as exc:  # noqa: BLE001
            status = classify_epmc_fetch_error(exc)
            if isinstance(exc, urllib.error.HTTPError):
                exc.close()
            if attempt == max_attempts or status not in {"RATE_LIMIT_429", "SERVER_ERROR_5XX", "TIMEOUT_OR_NETWORK"}:
                return None, status, f"attempts={attempt}; {str(exc)[:300]}"
            delay = base_backoff_seconds * (2 ** (attempt - 1))
            time.sleep(delay * random.uniform(0.75, 1.25))

    raise AssertionError("Europe PMC fetch loop did not produce an outcome")


def slice_fulltext_xml_for_allele(
    xml_text: str,
    *,
    allele: NormalizedAllele,
    pmid: str,
    pmcid: str,
    source_provider: EvidenceSourceProvider = "europe_pmc",
    max_hits: int = 20,
) -> FullTextSliceResult:
    """Slice JATS XML paragraphs and table rows matching or conflicting with target allele."""
    xml_hash = sha256_bytes(xml_text.encode("utf-8"))
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as exc:
        return FullTextSliceResult(
            pmid=pmid,
            pmcid=pmcid,
            source_provider=source_provider,
            allele_key=allele.allele_key,
            fetch_status="PARSE_ERROR",
            xml_sha256=xml_hash,
            error_message=str(exc)[:300],
        )

    matched_hits: list[FullTextHit] = []
    conflict_hits: list[FullTextHit] = []

    # 1. Scan body sections & paragraphs
    p_idx = 0
    for sec in root.iter():
        if _strip_ns(sec.tag) != "sec":
            continue
        sec_title = ""
        for child in sec:
            if _strip_ns(child.tag) == "title":
                sec_title = _clean_elem_text(child)[:60]
                break
        for child in sec:
            if _strip_ns(child.tag) != "p":
                continue
            p_idx += 1
            text = _clean_elem_text(child)
            if not text:
                continue
            verdict, tokens = classify_allele_hit(text, allele)
            if verdict == "ALLELE_MATCHED" and len(matched_hits) < max_hits:
                matched_hits.append(
                    FullTextHit(
                        pmid=pmid,
                        pmcid=pmcid,
                        source_provider=source_provider,
                        allele_key=allele.allele_key,
                        section_type="PARAGRAPH",
                        locator=f"{pmcid} | sec:{sec_title or 'body'} | p#{p_idx}",
                        matched_tokens=tokens,
                        allele_match_verdict=verdict,
                        verbatim_text=text[:1200],
                    )
                )
            elif verdict == "CONFLICTING_ALLELE_DETECTED" and len(conflict_hits) < max_hits:
                conflict_hits.append(
                    FullTextHit(
                        pmid=pmid,
                        pmcid=pmcid,
                        source_provider=source_provider,
                        allele_key=allele.allele_key,
                        section_type="PARAGRAPH",
                        locator=f"{pmcid} | sec:{sec_title or 'body'} | p#{p_idx}",
                        matched_tokens=tokens,
                        allele_match_verdict=verdict,
                        verbatim_text=text[:1200],
                    )
                )

    # 2. Scan tables (<table-wrap> -> <tr>)
    t_idx = 0
    for tw in root.iter():
        if _strip_ns(tw.tag) != "table-wrap":
            continue
        t_idx += 1
        label = f"Table {t_idx}"
        for child in tw:
            if _strip_ns(child.tag) == "label":
                label = _clean_elem_text(child) or label
                break

        headers: list[str] = []
        row_num = 0
        for tr in tw.iter():
            if _strip_ns(tr.tag) != "tr":
                continue
            row_num += 1
            cells = [_clean_elem_text(c) for c in tr if _strip_ns(c.tag) in {"th", "td"}]
            if not cells:
                continue
            if row_num == 1 and any(_strip_ns(c.tag) == "th" for c in tr):
                headers = cells
                continue
            row_text = " | ".join(cells)
            verdict, tokens = classify_allele_hit(row_text, allele)
            if verdict in {"ALLELE_MATCHED", "CONFLICTING_ALLELE_DETECTED"}:
                header_prefix = f"[Header: {' | '.join(headers)}] " if headers else ""
                full_row = (header_prefix + row_text)[:1200]
                hit = FullTextHit(
                    pmid=pmid,
                    pmcid=pmcid,
                    source_provider=source_provider,
                    allele_key=allele.allele_key,
                    section_type="TABLE_ROW",
                    locator=f"{pmcid} | {label} | row#{row_num}",
                    matched_tokens=tokens,
                    allele_match_verdict=verdict,
                    verbatim_text=full_row,
                    table_row_text=full_row[len(header_prefix):],
                )
                if verdict == "ALLELE_MATCHED" and len(matched_hits) < max_hits:
                    matched_hits.append(hit)
                elif verdict == "CONFLICTING_ALLELE_DETECTED" and len(conflict_hits) < max_hits:
                    conflict_hits.append(hit)

    return FullTextSliceResult(
        pmid=pmid,
        pmcid=pmcid,
        source_provider=source_provider,
        allele_key=allele.allele_key,
        fetch_status="FETCHED_XML",
        xml_sha256=xml_hash,
        allele_matched_hits=matched_hits,
        conflicting_allele_hits=conflict_hits,
    )


def slice_pubmed_abstract_xml_for_allele(
    xml_text: str,
    *,
    allele: NormalizedAllele,
    pmid: str,
    max_hits: int = 20,
) -> FullTextSliceResult:
    """Anchor PubMed title/abstract text without representing it as full text."""
    xml_hash = sha256_bytes(xml_text.encode("utf-8"))
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as exc:
        return FullTextSliceResult(
            pmid=pmid,
            allele_key=allele.allele_key,
            fetch_status="PARSE_ERROR",
            source_provider="ncbi_pubmed_abstract",
            content_scope="ABSTRACT_ONLY",
            xml_sha256=xml_hash,
            error_message=str(exc)[:300],
        )

    parts: list[str] = []
    for element in root.iter():
        if _strip_ns(element.tag) in {"ArticleTitle", "AbstractText"}:
            value = _clean_elem_text(element)
            if value:
                parts.append(value)
    text = " ".join(parts)
    verdict, tokens = classify_allele_hit(text, allele)
    matched_hits: list[FullTextHit] = []
    conflicting_hits: list[FullTextHit] = []
    if text and verdict in {"ALLELE_MATCHED", "CONFLICTING_ALLELE_DETECTED"}:
        hit = FullTextHit(
            pmid=pmid,
            source_provider="ncbi_pubmed_abstract",
            content_scope="ABSTRACT_ONLY",
            allele_key=allele.allele_key,
            section_type="PARAGRAPH",
            locator=f"PMID {pmid} | ABSTRACT",
            matched_tokens=tokens,
            allele_match_verdict=verdict,
            verbatim_text=text[:1200],
        )
        if verdict == "ALLELE_MATCHED":
            matched_hits.append(hit)
        else:
            conflicting_hits.append(hit)
    return FullTextSliceResult(
        pmid=pmid,
        allele_key=allele.allele_key,
        fetch_status="FETCHED_XML",
        source_provider="ncbi_pubmed_abstract",
        content_scope="ABSTRACT_ONLY",
        xml_sha256=xml_hash,
        allele_matched_hits=matched_hits[:max_hits],
        conflicting_allele_hits=conflicting_hits[:max_hits],
    )


def build_traceable_literature_clues(
    allele: NormalizedAllele,
    slice_results: list[FullTextSliceResult],
) -> list[EvidenceItem]:
    """Convert verified ALLELE_MATCHED full-text slices into traceable reference clues.

    Note: Full-text mention alone is NOT auto-upgraded to PS3/PS4; it is recorded
    as a traceable `ORIGINAL_PAPER` clue pending structured case/assay extraction
    (by LLM extractor or expert review), preventing false upgrades.
    """
    items: list[EvidenceItem] = []
    for sr in slice_results:
        for idx, hit in enumerate(sr.allele_matched_hits, start=1):
            items.append(
                EvidenceItem(
                    evidence_id=f"FT_{sr.pmid}_{sr.pmcid}_{idx}",
                    allele_key=allele.allele_key,
                    category="DATABASE_LABEL",
                    code="FULLTEXT_ALLELE_MENTION",
                    direction="PATHOGENIC",
                    strength="SUPPORTING",
                    dedup_entity_key=f"FULLTEXT:{sr.pmid}:{hit.locator}",
                    source_type="ORIGINAL_PAPER",
                    source_pmid=sr.pmid,
                    source_locator=hit.locator,
                    verbatim_quote=hit.verbatim_text[:400],
                    is_database_label_only=True,
                )
            )
    return items
