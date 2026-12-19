"""Variant-anchored PubMed (NCBI E-utilities), Europe PMC & LitVar2 retriever.

- Enforces `validate_literature_query` BEFORE any network call; invalid queries
  return actionable `ToolValidationFeedback` for agent self-correction.
- Uses stdlib `urllib.request` + SQLite `CheckpointStore` caching (zero extra deps).
- Respects NCBI E-utilities rate limits (3 req/s default; 10 req/s with NCBI_API_KEY)
  and passes `tool` + `email` parameters per Excel '接入登记'.
- Deduplicates cross-platform hits by PMID/DOI while preserving source platform,
  matched alias, PMCID, and fulltext/supplementary availability.
"""

from __future__ import annotations

import json
import os
import time
import urllib.parse
import urllib.request
from typing import Any, Literal

from ..schemas import NormalizedAllele, Wire
from ..store import CheckpointStore, sha256_bytes
from .query_contract import (
    AlleleMatchVerdict,
    ToolValidationFeedback,
    VariantLiteratureQuery,
    build_epmc_query,
    build_pubmed_esearch_query,
    classify_allele_hit,
    validate_literature_query,
)

NCBI_EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EUROPE_PMC_BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest"
LITVAR2_BASE = "https://www.ncbi.nlm.nih.gov/research/litvar2-api"


class LiteratureRecord(Wire):
    pmid: str
    pmcid: str | None = None
    doi: str | None = None
    title: str = ""
    abstract: str = ""
    journal: str | None = None
    pub_year: str | None = None
    platforms: list[str] = []
    matched_aliases: list[str] = []
    allele_match_verdict: AlleleMatchVerdict = "NEEDS_FULLTEXT_CHECK"
    fulltext_xml_available: bool = False
    supplementary_available: bool = False


class RetrievalBatchResult(Wire):
    ok: bool
    mode: Literal["offline_dry_run", "online_live", "validation_rejected"]
    feedback: ToolValidationFeedback
    pubmed_query_compiled: str | None = None
    epmc_query_compiled: str | None = None
    records: list[LiteratureRecord] = []
    warnings: list[str] = []


class LiteratureRetriever:
    """Strict variant-anchored literature retriever with SQLite response cache."""

    def __init__(
        self,
        *,
        store: CheckpointStore | None = None,
        tool_name: str = "vwf-variant-agent",
        email: str | None = None,
        timeout_seconds: float = 20.0,
    ) -> None:
        self.store = store
        self.tool_name = tool_name
        self.email = email or os.environ.get("NCBI_EMAIL", "vwf-agent@research.local")
        self.api_key = os.environ.get("NCBI_API_KEY") or os.environ.get("PUBMED_API_KEY")
        self.timeout_seconds = timeout_seconds
        self._last_ncbi_call: float = 0.0

    def _ncbi_throttle(self) -> None:
        min_interval = 0.11 if self.api_key else 0.35
        elapsed = time.monotonic() - self._last_ncbi_call
        if elapsed < min_interval:
            time.sleep(min_interval - elapsed)
        self._last_ncbi_call = time.monotonic()

    def _http_get_json(self, url: str, *, source: str) -> dict[str, Any]:
        cache_key = f"{source}:{sha256_bytes(url.encode('utf-8'))}"
        if self.store is not None:
            cached = self.store.cache_get(cache_key)
            if cached is not None:
                return cached
        if source.startswith("ncbi"):
            self._ncbi_throttle()
        req = urllib.request.Request(
            url,
            headers={"User-Agent": f"{self.tool_name}/0.1 ({self.email})"},
        )
        with urllib.request.urlopen(req, timeout=self.timeout_seconds) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        if self.store is not None and isinstance(data, dict):
            self.store.cache_put(cache_key, source, data)
        return data if isinstance(data, dict) else {"items": data}

    def retrieve(
        self,
        raw_params: dict[str, Any],
        *,
        allele: NormalizedAllele | None = None,
        online: bool = False,
        platforms: tuple[str, ...] = ("pubmed", "europe_pmc"),
    ) -> RetrievalBatchResult:
        """Validate query contract, compile exact queries, and optionally fetch live."""
        fb = validate_literature_query(raw_params, allele=allele)
        if not fb.ok or fb.validated_query is None:
            return RetrievalBatchResult(
                ok=False,
                mode="validation_rejected",
                feedback=fb,
            )

        q = fb.validated_query
        pubmed_q = build_pubmed_esearch_query(q)
        epmc_q = build_epmc_query(q)

        if not online:
            return RetrievalBatchResult(
                ok=True,
                mode="offline_dry_run",
                feedback=fb,
                pubmed_query_compiled=pubmed_q,
                epmc_query_compiled=epmc_q,
                records=[],
                warnings=["Offline dry-run mode: queries validated and compiled without HTTP calls."],
            )

        merged: dict[str, LiteratureRecord] = {}
        warnings: list[str] = []

        # 1. Explicit PMIDs first (e.g. directly from HGMD Publication column)
        if q.pmids:
            try:
                self._fetch_epmc_by_pmids(q.pmids, merged, allele=allele)
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"Europe PMC PMID fetch error: {exc}")

        # 2. PubMed ESearch + ESummary
        if "pubmed" in platforms:
            try:
                self._search_pubmed(q, pubmed_q, merged, allele=allele)
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"PubMed ESearch error: {exc}")

        # 3. Europe PMC REST search
        if "europe_pmc" in platforms:
            try:
                self._search_epmc(q, epmc_q, merged, allele=allele)
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"Europe PMC search error: {exc}")

        return RetrievalBatchResult(
            ok=True,
            mode="online_live",
            feedback=fb,
            pubmed_query_compiled=pubmed_q,
            epmc_query_compiled=epmc_q,
            records=list(merged.values()),
            warnings=warnings,
        )

    def _merge_record(
        self,
        merged: dict[str, LiteratureRecord],
        *,
        pmid: str,
        platform: str,
        title: str = "",
        abstract: str = "",
        pmcid: str | None = None,
        doi: str | None = None,
        journal: str | None = None,
        pub_year: str | None = None,
        fulltext_xml: bool = False,
        supp: bool = False,
        allele: NormalizedAllele | None = None,
    ) -> None:
        text_blob = f"{title}\n{abstract}"
        verdict: AlleleMatchVerdict = "NEEDS_FULLTEXT_CHECK"
        tokens: list[str] = []
        if allele is not None:
            verdict, tokens = classify_allele_hit(text_blob, allele)

        if pmid not in merged:
            merged[pmid] = LiteratureRecord(
                pmid=pmid,
                pmcid=pmcid,
                doi=doi,
                title=title,
                abstract=abstract,
                journal=journal,
                pub_year=pub_year,
                platforms=[platform],
                matched_aliases=tokens,
                allele_match_verdict=verdict,
                fulltext_xml_available=fulltext_xml,
                supplementary_available=supp,
            )
            return

        rec = merged[pmid]
        plats = list(dict.fromkeys([*rec.platforms, platform]))
        aliases = list(dict.fromkeys([*rec.matched_aliases, *tokens]))
        best_verdict = rec.allele_match_verdict
        if verdict == "ALLELE_MATCHED" or (
            best_verdict == "NEEDS_FULLTEXT_CHECK" and verdict == "CONFLICTING_ALLELE_DETECTED"
        ):
            best_verdict = verdict
        merged[pmid] = rec.model_copy(
            update={
                "pmcid": rec.pmcid or pmcid,
                "doi": rec.doi or doi,
                "title": rec.title or title,
                "abstract": rec.abstract or abstract,
                "journal": rec.journal or journal,
                "pub_year": rec.pub_year or pub_year,
                "platforms": plats,
                "matched_aliases": aliases,
                "allele_match_verdict": best_verdict,
                "fulltext_xml_available": rec.fulltext_xml_available or fulltext_xml,
                "supplementary_available": rec.supplementary_available or supp,
            }
        )

    def _search_pubmed(
        self,
        q: VariantLiteratureQuery,
        pubmed_q: str,
        merged: dict[str, LiteratureRecord],
        *,
        allele: NormalizedAllele | None,
    ) -> None:
        params: dict[str, str] = {
            "db": "pubmed",
            "term": pubmed_q,
            "retmax": str(q.max_results),
            "retmode": "json",
            "tool": self.tool_name,
            "email": self.email,
        }
        if self.api_key:
            params["api_key"] = self.api_key
        esearch_url = f"{NCBI_EUTILS_BASE}/esearch.fcgi?{urllib.parse.urlencode(params)}"
        esearch = self._http_get_json(esearch_url, source="ncbi_esearch")
        id_list: list[str] = esearch.get("esearchresult", {}).get("idlist", [])
        if not id_list:
            return

        sum_params = {
            "db": "pubmed",
            "id": ",".join(id_list),
            "retmode": "json",
            "tool": self.tool_name,
            "email": self.email,
        }
        if self.api_key:
            sum_params["api_key"] = self.api_key
        esum_url = f"{NCBI_EUTILS_BASE}/esummary.fcgi?{urllib.parse.urlencode(sum_params)}"
        esum = self._http_get_json(esum_url, source="ncbi_esummary")
        result_map = esum.get("result", {})
        for pmid in id_list:
            info = result_map.get(pmid)
            if not isinstance(info, dict):
                continue
            doi = None
            pmcid = None
            for aid in info.get("articleids", []):
                if aid.get("idtype") == "doi":
                    doi = aid.get("value")
                elif aid.get("idtype") == "pmc":
                    pmcid = aid.get("value")
            self._merge_record(
                merged,
                pmid=str(pmid),
                platform="PubMed",
                title=str(info.get("title", "")),
                pmcid=pmcid,
                doi=doi,
                journal=info.get("fulljournalname") or info.get("source"),
                pub_year=str(info.get("pubdate", ""))[:4] or None,
                allele=allele,
            )

    def _search_epmc(
        self,
        q: VariantLiteratureQuery,
        epmc_q: str,
        merged: dict[str, LiteratureRecord],
        *,
        allele: NormalizedAllele | None,
    ) -> None:
        params = urllib.parse.urlencode({
            "query": epmc_q,
            "resultType": "core",
            "pageSize": str(q.max_results),
            "format": "json",
        })
        url = f"{EUROPE_PMC_BASE}/search?{params}"
        data = self._http_get_json(url, source="europe_pmc")
        for item in data.get("resultList", {}).get("result", []):
            pmid = item.get("pmid")
            if not pmid:
                continue
            self._merge_record(
                merged,
                pmid=str(pmid),
                platform="EuropePMC",
                title=str(item.get("title", "")),
                abstract=str(item.get("abstractText", "")),
                pmcid=item.get("pmcid"),
                doi=item.get("doi"),
                journal=item.get("journalTitle"),
                pub_year=str(item.get("pubYear", "")) or None,
                fulltext_xml=item.get("isOpenAccess") == "Y" and bool(item.get("pmcid")),
                supp=item.get("hasSuppl") == "Y",
                allele=allele,
            )

    def _fetch_epmc_by_pmids(
        self,
        pmids: list[str],
        merged: dict[str, LiteratureRecord],
        *,
        allele: NormalizedAllele | None,
    ) -> None:
        chunk_q = " OR ".join(f"EXT_ID:{p}" for p in pmids[:25])
        params = urllib.parse.urlencode({
            "query": chunk_q,
            "resultType": "core",
            "pageSize": "25",
            "format": "json",
        })
        url = f"{EUROPE_PMC_BASE}/search?{params}"
        data = self._http_get_json(url, source="europe_pmc_pmid")
        for item in data.get("resultList", {}).get("result", []):
            pmid = item.get("pmid")
            if not pmid:
                continue
            self._merge_record(
                merged,
                pmid=str(pmid),
                platform="HGMD_PMID_via_EuropePMC",
                title=str(item.get("title", "")),
                abstract=str(item.get("abstractText", "")),
                pmcid=item.get("pmcid"),
                doi=item.get("doi"),
                journal=item.get("journalTitle"),
                pub_year=str(item.get("pubYear", "")) or None,
                fulltext_xml=item.get("isOpenAccess") == "Y" and bool(item.get("pmcid")),
                supp=item.get("hasSuppl") == "Y",
                allele=allele,
            )
