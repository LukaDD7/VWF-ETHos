"""Regression tests for explicitly scoped Phase 4.3 NCBI coverage recovery."""

from __future__ import annotations

import sys
import urllib.parse
from io import BytesIO
from pathlib import Path
from typing import Any

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from vwf_agent.adapters.coverage_recovery import (  # noqa: E402
    fallback_allowed,
    fetch_ncbi_pmc_fulltext,
    fetch_pubmed_abstract_xml,
)
from vwf_agent.adapters.fulltext_slicer import (  # noqa: E402
    slice_fulltext_xml_for_allele,
    slice_pubmed_abstract_xml_for_allele,
)
from vwf_agent.normalize import normalize_allele  # noqa: E402
from vwf_agent.store import CheckpointStore  # noqa: E402


def _xml_response(content: bytes) -> Any:
    response = BytesIO(content)
    response.status = 200
    response.headers = {"Content-Type": "application/xml"}
    response.__enter__ = lambda: response
    response.__exit__ = lambda *_args: None
    return response


def _target(hgvs_c: str = "c.3797C>A"):
    return normalize_allele(raw_hgvs_c=hgvs_c)


def test_ncbi_pmc_fallback_marks_fulltext_source_and_reuses_cache(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    store = CheckpointStore(tmp_path / "state.sqlite3")
    calls: list[str] = []
    xml = b"<article><body><sec><p>VWF c.3797C>A was observed.</p></sec></body></article>"

    def fetch(request: Any, **_kwargs: Any) -> Any:
        calls.append(request.full_url)
        return _xml_response(xml)

    import urllib.request

    monkeypatch.setattr(urllib.request, "urlopen", fetch)
    fetched, status, error, from_cache = fetch_ncbi_pmc_fulltext("PMC123", store=store)
    assert status == "FETCHED_XML"
    assert error is None
    assert from_cache is False
    assert fetched is not None
    slice_result = slice_fulltext_xml_for_allele(
        fetched,
        allele=_target(),
        pmid="12345678",
        pmcid="PMC123",
        source_provider="ncbi_pmc",
    )
    assert slice_result.source_provider == "ncbi_pmc"
    assert slice_result.content_scope == "FULLTEXT_XML"
    assert slice_result.allele_matched_hits[0].source_provider == "ncbi_pmc"
    assert slice_result.allele_matched_hits[0].content_scope == "FULLTEXT_XML"
    cached, cached_status, cached_error, was_cached = fetch_ncbi_pmc_fulltext("PMC123", store=store)
    assert (cached, cached_status, cached_error, was_cached) == (fetched, "FETCHED_XML", None, True)
    assert len(calls) == 1


def test_ncbi_pmc_response_without_body_is_not_fulltext(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    store = CheckpointStore(tmp_path / "state.sqlite3")
    import urllib.request

    monkeypatch.setattr(
        urllib.request,
        "urlopen",
        lambda *_args, **_kwargs: _xml_response(b"<article><front><title>Title only</title></front></article>"),
    )
    xml, status, error, cached = fetch_ncbi_pmc_fulltext("PMC124", store=store)
    assert xml is None
    assert status == "NO_BODY"
    assert "no non-empty body" in (error or "")
    assert cached is False
    assert store.cache_get("ncbi_pmc_fulltext_xml:PMC124") is None


def test_pubmed_fallback_is_explicitly_abstract_only_and_cached(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    store = CheckpointStore(tmp_path / "state.sqlite3")
    calls: list[str] = []
    xml = (
        b"<PubmedArticleSet><PubmedArticle><MedlineCitation><Article>"
        b"<ArticleTitle>VWF c.3797C>A and bleeding</ArticleTitle>"
        b"<Abstract><AbstractText>Cases with VWF c.3797C>A were reviewed.</AbstractText></Abstract>"
        b"</Article></MedlineCitation></PubmedArticle></PubmedArticleSet>"
    )

    def fetch(request: Any, **_kwargs: Any) -> Any:
        calls.append(request.full_url)
        return _xml_response(xml)

    import urllib.request

    monkeypatch.setattr(urllib.request, "urlopen", fetch)
    fetched, status, error, from_cache = fetch_pubmed_abstract_xml("12345678", store=store)
    assert status == "FETCHED_ABSTRACT_XML"
    assert error is None
    assert from_cache is False
    assert fetched is not None
    assert urllib.parse.parse_qs(urllib.parse.urlparse(calls[0]).query)["db"] == ["pubmed"]
    slice_result = slice_pubmed_abstract_xml_for_allele(fetched, allele=_target(), pmid="12345678")
    assert slice_result.source_provider == "ncbi_pubmed_abstract"
    assert slice_result.content_scope == "ABSTRACT_ONLY"
    assert slice_result.allele_matched_hits[0].source_provider == "ncbi_pubmed_abstract"
    assert slice_result.allele_matched_hits[0].content_scope == "ABSTRACT_ONLY"
    _, cached_status, _, was_cached = fetch_pubmed_abstract_xml("12345678", store=store)
    assert cached_status == "FETCHED_ABSTRACT_XML"
    assert was_cached is True
    assert len(calls) == 1


def test_conflicting_allele_hits_are_quarantined_for_fulltext_and_abstract(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    store = CheckpointStore(tmp_path / "state.sqlite3")
    fulltext = (
        "<article><body><sec><p>VWF c.3797C&gt;T was reported in the cohort.</p></sec></body></article>"
    )
    fulltext_result = slice_fulltext_xml_for_allele(
        fulltext,
        allele=_target(),
        pmid="11111111",
        pmcid="PMC125",
        source_provider="ncbi_pmc",
    )
    abstract_xml = (
        "<PubmedArticleSet><ArticleTitle>VWF c.3797C&gt;T and bleeding</ArticleTitle></PubmedArticleSet>"
    )
    abstract_result = slice_pubmed_abstract_xml_for_allele(
        abstract_xml, allele=_target(), pmid="11111112"
    )
    assert not fulltext_result.allele_matched_hits
    assert fulltext_result.conflicting_allele_hits[0].allele_match_verdict == "CONFLICTING_ALLELE_DETECTED"
    assert not abstract_result.allele_matched_hits
    assert abstract_result.conflicting_allele_hits[0].allele_match_verdict == "CONFLICTING_ALLELE_DETECTED"
    assert abstract_result.conflicting_allele_hits[0].content_scope == "ABSTRACT_ONLY"
    assert fallback_allowed("SERVER_ERROR_5XX")
    assert fallback_allowed("TIMEOUT_OR_NETWORK")
    assert not fallback_allowed("NOT_OPEN_ACCESS_404")
    assert not fallback_allowed("FORBIDDEN_403")

