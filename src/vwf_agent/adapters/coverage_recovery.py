"""Explicit cached NCBI coverage fallback for Phase 4.3 audits."""

from __future__ import annotations

import socket
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from typing import Literal

from ..store import CheckpointStore

RecoveryStatus = Literal[
    "FETCHED_XML",
    "FETCHED_ABSTRACT_XML",
    "HTTP_ERROR",
    "TIMEOUT_OR_NETWORK",
    "PARSE_ERROR",
    "NO_BODY",
    "DRY_RUN",
]


def _local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1] if "}" in tag else tag


def _read_cache(store: CheckpointStore | None, key: str, field: str) -> str | None:
    if store is None:
        return None
    value = store.cache_get(key)
    payload = value.get(field) if isinstance(value, dict) else None
    return payload if isinstance(payload, str) else None


def _fetch_xml(
    url: str,
    *,
    timeout_seconds: float,
    max_bytes: int,
) -> tuple[str | None, int | None, str | None]:
    request = urllib.request.Request(
        url,
        headers={"Accept": "application/xml", "User-Agent": "vwf-variant-agent/0.1 (vwf-agent@research.local)"},
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout_seconds) as response:
            chunks: list[bytes] = []
            total = 0
            while True:
                chunk = response.read(min(65536, max_bytes - total + 1))
                if not chunk:
                    break
                chunks.append(chunk)
                total += len(chunk)
                if total > max_bytes:
                    return None, response.status, "XML_TOO_LARGE"
            body = b"".join(chunks).decode("utf-8", errors="replace")
            ET.fromstring(body)
            return body, response.status, None
    except urllib.error.HTTPError as error:
        status = error.code
        error.close()
        return None, status, "HTTP_ERROR"
    except (TimeoutError, socket.timeout, ConnectionError, urllib.error.URLError) as error:
        return None, None, f"{type(error).__name__}: {str(error)[:200]}"
    except ET.ParseError as error:
        return None, None, f"PARSE_ERROR: {str(error)[:200]}"


def fetch_ncbi_pmc_fulltext(
    pmcid: str,
    *,
    store: CheckpointStore | None,
    online: bool = True,
    timeout_seconds: float = 20.0,
    max_bytes: int = 5_000_000,
) -> tuple[str | None, RecoveryStatus, str | None, bool]:
    """Fetch PMC XML, accepting it as full text only when it contains a body."""
    key = f"ncbi_pmc_fulltext_xml:{pmcid}"
    cached = _read_cache(store, key, "xml")
    if cached is not None:
        return cached, "FETCHED_XML", None, True
    if not online:
        return None, "DRY_RUN", None, False
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(
        {"db": "pmc", "id": pmcid, "retmode": "xml"}
    )
    xml_text, http_status, error = _fetch_xml(url, timeout_seconds=timeout_seconds, max_bytes=max_bytes)
    if xml_text is None:
        status: RecoveryStatus = "HTTP_ERROR" if http_status is not None else (
            "PARSE_ERROR" if error and error.startswith("PARSE_ERROR") else "TIMEOUT_OR_NETWORK"
        )
        return None, status, f"http_status={http_status}; {error}", False
    root = ET.fromstring(xml_text)
    has_body = any(_local_name(node.tag) == "body" and " ".join(" ".join(node.itertext()).split()) for node in root.iter())
    if not has_body:
        return None, "NO_BODY", "NCBI PMC XML contains no non-empty body element", False
    if store is not None:
        store.cache_put(key, "ncbi_pmc_fulltext_xml", {"xml": xml_text})
    return xml_text, "FETCHED_XML", None, False


def fetch_pubmed_abstract_xml(
    pmid: str,
    *,
    store: CheckpointStore | None,
    online: bool = True,
    timeout_seconds: float = 20.0,
    max_bytes: int = 5_000_000,
) -> tuple[str | None, RecoveryStatus, str | None, bool]:
    """Fetch PubMed XML with title/abstract, explicitly scoped as abstract-only."""
    key = f"pubmed_abstract_xml:{pmid}"
    cached = _read_cache(store, key, "xml")
    if cached is not None:
        return cached, "FETCHED_ABSTRACT_XML", None, True
    if not online:
        return None, "DRY_RUN", None, False
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "id": pmid, "retmode": "xml"}
    )
    xml_text, http_status, error = _fetch_xml(url, timeout_seconds=timeout_seconds, max_bytes=max_bytes)
    if xml_text is None:
        status: RecoveryStatus = "HTTP_ERROR" if http_status is not None else (
            "PARSE_ERROR" if error and error.startswith("PARSE_ERROR") else "TIMEOUT_OR_NETWORK"
        )
        return None, status, f"http_status={http_status}; {error}", False
    root = ET.fromstring(xml_text)
    has_title_or_abstract = any(
        _local_name(node.tag) in {"ArticleTitle", "AbstractText"} and " ".join(" ".join(node.itertext()).split())
        for node in root.iter()
    )
    if not has_title_or_abstract:
        return None, "PARSE_ERROR", "PubMed XML contains no article title or abstract", False
    if store is not None:
        store.cache_put(key, "pubmed_abstract_xml", {"xml": xml_text})
    return xml_text, "FETCHED_ABSTRACT_XML", None, False


def fallback_allowed(epmc_status: str) -> bool:
    """NCBI fallback requires an explicit Europe PMC server/network failure."""
    return epmc_status in {"SERVER_ERROR_5XX", "TIMEOUT_OR_NETWORK"}


