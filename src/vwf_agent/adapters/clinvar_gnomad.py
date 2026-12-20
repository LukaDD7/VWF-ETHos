"""ClinVar VCV XML & gnomAD v4 live + local-slice adapters (Phase 2).

- ClinVarAdapter parses VCV XML (supporting both 2024+ GermlineClassification and
  legacy ClinicalSignificance schemas) into SCV submission records, conflict
  breakdowns, and database-label reference items (NEVER direct ACMG points).
- ClinVarClient fetches live VCV XML from NCBI E-utilities with SQLite caching,
  optional NCBI_API_KEY, polite rate limiting, and hard read deadlines.
- GnomadClient queries live gnomAD v4.1 GraphQL (variant + GRCh38 site coverage)
  with SQLite caching and hard read deadlines, enforcing VWFP1 homologous-region
  coverage/AN verification.
- GnomadSliceAdapter reads a local GRCh38 chr12 TSV/CSV slice (offline fallback).
- build_population_evidence_items() maps verified PopulationFrequency to official
  ClinGen VWD VCEP v1.0 (GN081 / GN090) & ACMG/AMP 2015 population criteria
  (BA1 / BS1 / PM2_Supporting) while respecting VWFP1 low-coverage/AN guards.
"""

from __future__ import annotations

import csv
import json
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from typing import Any

from ..schemas import EvidenceItem, NormalizedAllele, PopulationFrequency, RuleSetId, Wire
from ..store import CheckpointStore

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GNOMAD_GRAPHQL_URL = "https://gnomad.broadinstitute.org/api"

# Major gnomAD v4 genetic ancestry group IDs (exclude sex-stratified / remaining)
GNOMAD_MAJOR_POPS = {"afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas"}


class ClinVarSubmission(Wire):
    scv_accession: str
    submitter: str | None = None
    clinical_significance: str | None = None
    review_status: str | None = None
    last_evaluated: str | None = None
    submitted_conditions: list[str] = []
    observed_zygosity: str | None = None
    pmids: list[str] = []


class ClinVarRecord(Wire):
    vcv_accession: str
    variation_id: str | None = None
    grch38_chrom: str | None = None
    grch38_pos: int | None = None
    grch38_ref: str | None = None
    grch38_alt: str | None = None
    review_status: str | None = None
    germline_classification: str | None = None
    last_evaluated: str | None = None
    conflict_breakdown: dict[str, int] = {}
    all_pmids: list[str] = []
    submissions: list[ClinVarSubmission] = []
    fetch_status: str = "PARSED"
    error_message: str | None = None


def _http_read_bytes(
    req: urllib.request.Request,
    *,
    timeout_seconds: float = 15.0,
    max_bytes: int = 5_000_000,
) -> bytes:
    deadline = time.monotonic() + timeout_seconds
    with urllib.request.urlopen(req, timeout=timeout_seconds) as resp:
        chunks: list[bytes] = []
        total = 0
        while True:
            if time.monotonic() > deadline:
                raise TimeoutError(f"HTTP read deadline exceeded ({timeout_seconds}s)")
            chunk = resp.read(65536)
            if not chunk:
                break
            chunks.append(chunk)
            total += len(chunk)
            if total > max_bytes:
                raise ValueError(f"HTTP response exceeded max_bytes ({max_bytes})")
        return b"".join(chunks)


class ClinVarAdapter:
    """Parse ClinVar VCV XML into structured SCV records and reference-only evidence clues."""

    @staticmethod
    def _grch38_variant_location(
        vcv_el: ET.Element,
        variation_id: str | None,
    ) -> tuple[str, int, str, str] | None:
        candidates: list[tuple[bool, str, int, str, str]] = []

        for simple_allele in vcv_el.iter():
            if simple_allele.tag.rsplit("}", 1)[-1] != "SimpleAllele":
                continue
            simple_variation_id = simple_allele.attrib.get("VariationID")
            if variation_id and simple_variation_id and simple_variation_id != variation_id:
                continue

            for location in simple_allele.iter():
                if location.tag.rsplit("}", 1)[-1] != "SequenceLocation":
                    continue
                if location.attrib.get("Assembly", "").upper() != "GRCH38":
                    continue
                chrom = (location.attrib.get("Chr") or "").removeprefix("chr").strip()
                position_text = location.attrib.get("positionVCF") or location.attrib.get("start")
                reference = (
                    location.attrib.get("referenceAlleleVCF")
                    or location.attrib.get("referenceAllele")
                    or ""
                ).strip().upper()
                alternate = (
                    location.attrib.get("alternateAlleleVCF")
                    or location.attrib.get("alternateAllele")
                    or ""
                ).strip().upper()
                if not chrom or not position_text or not reference or not alternate:
                    continue
                try:
                    position = int(position_text)
                except ValueError:
                    continue
                candidates.append(
                    (
                        location.attrib.get("forDisplay", "").lower() == "true",
                        chrom,
                        position,
                        reference,
                        alternate,
                    )
                )

        displayed = [candidate for candidate in candidates if candidate[0]]
        selected = displayed if displayed else candidates
        unique_locations = list(dict.fromkeys(candidate[1:] for candidate in selected))
        if len(unique_locations) != 1:
            return None
        return unique_locations[0]

    @staticmethod
    def parse_vcv_xml(xml_text: str) -> ClinVarRecord:
        root = ET.fromstring(xml_text)
        vcv_found = root.find(".//VariationArchive")
        vcv_el = vcv_found if vcv_found is not None else root
        vcv_acc = vcv_el.attrib.get("Accession", "UNKNOWN_VCV")
        variation_id = vcv_el.attrib.get("VariationID")
        grch38_location = ClinVarAdapter._grch38_variant_location(vcv_el, variation_id)

        # Support both 2024+ GermlineClassification and legacy ClinicalSignificance
        gc_el = vcv_el.find(".//Classifications/GermlineClassification")
        if gc_el is not None:
            review_status = gc_el.findtext("ReviewStatus")
            germ_class = gc_el.findtext("Description")
            last_eval = gc_el.attrib.get("DateLastEvaluated")
        else:
            cs_el = vcv_el.find(".//InterpretedRecord/Interpretations/Interpretation")
            review_status = vcv_el.findtext(".//ReviewStatus")
            germ_class = (
                cs_el.findtext("Description") if cs_el is not None else vcv_el.findtext(".//ClinicalSignificance/Description")
            )
            last_eval = cs_el.attrib.get("DateLastEvaluated") if cs_el is not None else None

        submissions: list[ClinVarSubmission] = []
        all_pmids_ordered: list[str] = []
        sig_counter: Counter[str] = Counter()

        for scv in vcv_el.findall(".//ClinicalAssertion"):
            acc_el = scv.find("ClinVarAccession")
            scv_acc = (
                acc_el.attrib.get("Acc") or acc_el.attrib.get("Accession") or "UNKNOWN_SCV"
                if acc_el is not None
                else "UNKNOWN_SCV"
            )
            submitter = acc_el.attrib.get("SubmitterName") if acc_el is not None else None

            cls_el = scv.find("Classification")
            if cls_el is not None:
                clin_sig = cls_el.findtext("GermlineClassification") or cls_el.findtext("Description")
                scv_review = cls_el.findtext("ReviewStatus")
                scv_eval = cls_el.attrib.get("DateLastEvaluated")
            else:
                cs_sub = scv.find("ClinicalSignificance")
                clin_sig = cs_sub.findtext("Description") if cs_sub is not None else None
                scv_review = cs_sub.findtext("ReviewStatus") if cs_sub is not None else None
                scv_eval = cs_sub.attrib.get("DateLastEvaluated") if cs_sub is not None else None

            if clin_sig:
                norm_sig = clin_sig.strip()
                norm_sig = norm_sig[0].upper() + norm_sig[1:].lower() if norm_sig else norm_sig
                sig_counter[norm_sig] += 1

            conditions = list(
                dict.fromkeys(
                    (el.text or "").strip()
                    for el in scv.findall(".//TraitSet/Trait/Name/ElementValue")
                    if (el.text or "").strip()
                )
            )
            zyg = scv.findtext(".//ObservedIn/Sample/Zygosity") or scv.findtext(
                ".//ObservedIn/Sample/AlleleOrigin"
            )
            pmids = list(
                dict.fromkeys(
                    (el.text or "").strip()
                    for el in scv.findall(".//Citation/ID[@Source='PubMed']")
                    if (el.text or "").strip() and (el.text or "").strip().isdigit()
                )
            )
            for p in pmids:
                if p not in all_pmids_ordered:
                    all_pmids_ordered.append(p)

            submissions.append(
                ClinVarSubmission(
                    scv_accession=scv_acc,
                    submitter=submitter,
                    clinical_significance=clin_sig.strip() if clin_sig else None,
                    review_status=scv_review.strip() if scv_review else None,
                    last_evaluated=scv_eval,
                    submitted_conditions=conditions,
                    observed_zygosity=zyg.strip() if zyg else None,
                    pmids=pmids,
                )
            )

        return ClinVarRecord(
            vcv_accession=vcv_acc,
            variation_id=variation_id,
            grch38_chrom=grch38_location[0] if grch38_location else None,
            grch38_pos=grch38_location[1] if grch38_location else None,
            grch38_ref=grch38_location[2] if grch38_location else None,
            grch38_alt=grch38_location[3] if grch38_location else None,
            review_status=review_status.strip() if review_status else None,
            germline_classification=germ_class.strip() if germ_class else None,
            last_evaluated=last_eval,
            conflict_breakdown=dict(sig_counter),
            all_pmids=all_pmids_ordered,
            submissions=submissions,
            fetch_status="PARSED",
        )

    @staticmethod
    def to_reference_evidence(record: ClinVarRecord, allele: NormalizedAllele) -> list[EvidenceItem]:
        """Convert SCV records into reference-only DATABASE_LABEL items (never score ACMG points)."""
        items: list[EvidenceItem] = []
        for sub in record.submissions:
            items.append(
                EvidenceItem(
                    evidence_id=f"CLINVAR_{sub.scv_accession}",
                    allele_key=allele.allele_key,
                    category="DATABASE_LABEL",
                    code="CLINVAR_SCV",
                    direction="PATHOGENIC",
                    strength="SUPPORTING",
                    dedup_entity_key=f"CLINVAR:{sub.scv_accession}",
                    source_type="CLINVAR_SCV",
                    source_pmid=sub.pmids[0] if sub.pmids else None,
                    source_locator=f"{record.vcv_accession}/{sub.scv_accession}",
                    verbatim_quote=(
                        f"{sub.submitter or 'Unknown submitter'} | "
                        f"{sub.clinical_significance or ''} | "
                        f"{', '.join(sub.submitted_conditions[:3])}"
                    )[:400],
                    is_database_label_only=True,
                )
            )
        return items


class ClinVarClient:
    """Live NCBI E-utilities ClinVar VCV XML fetcher with SQLite caching."""

    def __init__(
        self,
        *,
        store: CheckpointStore | None = None,
        api_key: str | None = None,
        timeout_seconds: float = 15.0,
    ) -> None:
        self.store = store
        self.api_key = api_key or os.environ.get("NCBI_API_KEY") or os.environ.get("PUBMED_API_KEY")
        self.timeout_seconds = timeout_seconds
        self._last_call_ts = 0.0

    def _throttle(self) -> None:
        min_gap = 0.12 if self.api_key else 0.36
        elapsed = time.monotonic() - self._last_call_ts
        if elapsed < min_gap:
            time.sleep(min_gap - elapsed)
        self._last_call_ts = time.monotonic()

    def _eutils_params(self, extra: dict[str, str]) -> str:
        params = dict(extra)
        params["tool"] = "vwf-variant-agent"
        params["email"] = "vwf-agent@research.local"
        if self.api_key:
            params["api_key"] = self.api_key
        return urllib.parse.urlencode(params)

    @staticmethod
    def _extract_variation_id(vcv_str: str | None) -> str | None:
        if not vcv_str:
            return None
        s = vcv_str.strip().upper()
        m = re.match(r"^VCV0*(\d+)(?:\.\d+)?$", s)
        if m:
            return m.group(1)
        if s.isdigit():
            return str(int(s))
        return None

    def _search_variation_id(self, allele: NormalizedAllele) -> str | None:
        terms: list[str] = []
        if allele.canonical_hgvs_c:
            terms.append(f'VWF[gene] AND "{allele.canonical_hgvs_c}"')
        if allele.rsid:
            terms.append(f"VWF[gene] AND {allele.rsid}")
        if not terms:
            return None

        for term in terms:
            cache_key = f"clinvar_esearch:{term}"
            if self.store is not None:
                cached = self.store.cache_get(cache_key)
                if cached is not None:
                    ids = cached.get("idlist") or []
                    if ids:
                        return str(ids[0])
                    continue
            self._throttle()
            qs = self._eutils_params({"db": "clinvar", "term": term, "retmode": "json", "retmax": "5"})
            req = urllib.request.Request(
                f"{EUTILS_BASE}/esearch.fcgi?{qs}",
                headers={"User-Agent": "vwf-variant-agent/0.1"},
            )
            raw = _http_read_bytes(req, timeout_seconds=self.timeout_seconds)
            data = json.loads(raw.decode("utf-8", errors="replace"))
            idlist = data.get("esearchresult", {}).get("idlist", [])
            if self.store is not None:
                self.store.cache_put(cache_key, "clinvar_esearch", {"idlist": idlist})
            if idlist:
                return str(idlist[0])
        return None

    def fetch_for_allele(self, allele: NormalizedAllele, *, online: bool = False) -> ClinVarRecord:
        vid = self._extract_variation_id(allele.clinvar_vcv)
        if vid is None and online:
            try:
                vid = self._search_variation_id(allele)
            except Exception as exc:  # noqa: BLE001
                return ClinVarRecord(
                    vcv_accession=allele.clinvar_vcv or "UNKNOWN_VCV",
                    fetch_status="HTTP_UNAVAILABLE",
                    error_message=str(exc)[:300],
                )

        if vid is None:
            return ClinVarRecord(
                vcv_accession=allele.clinvar_vcv or "NOT_FOUND",
                fetch_status="DRY_RUN" if not online else "NOT_FOUND",
            )

        cache_key = f"clinvar_vcv_xml:{vid}"
        if self.store is not None:
            cached = self.store.cache_get(cache_key)
            if cached is not None and isinstance(cached.get("xml"), str):
                rec = ClinVarAdapter.parse_vcv_xml(cached["xml"])
                rec.fetch_status = "CACHED_XML"
                return rec

        if not online:
            return ClinVarRecord(
                vcv_accession=allele.clinvar_vcv or f"VCV{int(vid):09d}",
                variation_id=vid,
                fetch_status="DRY_RUN",
            )

        self._throttle()
        qs = self._eutils_params({"db": "clinvar", "rettype": "vcv", "is_variationid": "true", "id": vid})
        req = urllib.request.Request(
            f"{EUTILS_BASE}/efetch.fcgi?{qs}",
            headers={"User-Agent": "vwf-variant-agent/0.1"},
        )
        try:
            raw = _http_read_bytes(req, timeout_seconds=self.timeout_seconds)
            xml_text = raw.decode("utf-8", errors="replace")
            if self.store is not None:
                self.store.cache_put(cache_key, "clinvar_vcv_xml", {"xml": xml_text})
            rec = ClinVarAdapter.parse_vcv_xml(xml_text)
            rec.fetch_status = "FETCHED_XML"
            return rec
        except Exception as exc:  # noqa: BLE001
            return ClinVarRecord(
                vcv_accession=allele.clinvar_vcv or f"VCV{int(vid):09d}",
                variation_id=vid,
                fetch_status="HTTP_UNAVAILABLE",
                error_message=str(exc)[:300],
            )


class GnomadClient:
    """Live gnomAD v4.1 GraphQL client (variant frequency + GRCh38 site coverage)."""

    VARIANT_QUERY = """
    query VariantQuery($variantId: String!) {
      variant(variantId: $variantId, dataset: gnomad_r4) {
        variant_id
        flags
        exome {
          ac
          an
          af
          filters
          homozygote_count
          populations { id ac an homozygote_count }
        }
        genome {
          ac
          an
          af
          filters
          homozygote_count
          populations { id ac an homozygote_count }
        }
      }
    }
    """

    COVERAGE_QUERY = """
    query CoverageQuery($start: Int!, $stop: Int!) {
      region(chrom: "12", start: $start, stop: $stop, reference_genome: GRCh38) {
        coverage(dataset: gnomad_r4) {
          exome { pos mean over_20 }
          genome { pos mean over_20 }
        }
      }
    }
    """

    def __init__(
        self,
        *,
        store: CheckpointStore | None = None,
        min_coverage: float = 20.0,
        min_an: int = 10000,
        timeout_seconds: float = 15.0,
    ) -> None:
        self.store = store
        self.min_coverage = min_coverage
        self.min_an = min_an
        self.timeout_seconds = timeout_seconds

    @staticmethod
    def allele_to_variant_id(allele: NormalizedAllele) -> str | None:
        if allele.grch38_pos and allele.grch38_ref and allele.grch38_alt:
            chrom = (allele.grch38_chrom or "12").replace("chr", "").strip()
            return f"{chrom}-{allele.grch38_pos}-{allele.grch38_ref.upper()}-{allele.grch38_alt.upper()}"
        return None

    def _graphql(self, query: str, variables: dict[str, Any]) -> dict[str, Any]:
        payload = json.dumps({"query": query, "variables": variables}).encode("utf-8")
        req = urllib.request.Request(
            GNOMAD_GRAPHQL_URL,
            data=payload,
            headers={
                "Content-Type": "application/json",
                "User-Agent": "vwf-variant-agent/0.1 (vwf-agent@research.local)",
            },
        )
        raw = _http_read_bytes(req, timeout_seconds=self.timeout_seconds)
        return json.loads(raw.decode("utf-8", errors="replace"))

    @staticmethod
    def compute_grpmax_af(populations: list[dict[str, Any]] | None, *, min_pop_an: int = 200) -> float | None:
        if not populations:
            return None
        best: float | None = None
        for pop in populations:
            pid = str(pop.get("id") or "").lower()
            if pid not in GNOMAD_MAJOR_POPS:
                continue
            an = pop.get("an") or 0
            ac = pop.get("ac") or 0
            if an >= min_pop_an:
                af = ac / an
                if best is None or af > best:
                    best = af
        return best

    @staticmethod
    def parse_graphql_payload(
        allele: NormalizedAllele,
        variant_data: dict[str, Any] | None,
        coverage_data: dict[str, Any] | None = None,
        *,
        min_coverage: float = 20.0,
        min_an: int = 10000,
    ) -> PopulationFrequency:
        mean_cov: float | None = None
        if coverage_data:
            cov_block = (coverage_data.get("region") or {}).get("coverage") or {}
            ex_cov = cov_block.get("exome") or []
            ge_cov = cov_block.get("genome") or []
            vals = [float(x["mean"]) for x in (ex_cov + ge_cov) if x.get("mean") is not None]
            if vals:
                mean_cov = round(max(vals), 2)

        if not variant_data:
            cov_ok = (mean_cov is not None and mean_cov >= min_coverage) if mean_cov is not None else (
                False if allele.in_vwfp1_homologous_region else None
            )
            # When absent from gnomAD v4, site coverage >= 20x in gnomAD v4 (~800k samples)
            # serves as the primary adequacy gate; in VWFP1 region require explicit coverage.
            an_ok = True if (cov_ok is True) else (False if allele.in_vwfp1_homologous_region else None)
            return PopulationFrequency(
                source="gnomAD_v4.1_graphql",
                version="v4.1",
                dataset="joint",
                qc_pass=True if cov_ok is True else None,
                ac=0,
                an=None,
                af=0.0,
                grpmax_af=0.0,
                hom_count=0,
                mean_coverage=mean_cov,
                coverage_adequate=cov_ok,
                an_adequate=an_ok,
                status="NOT_DETECTED",
                descriptive_af_lt_001=True,
            )

        # Support explicit joint block OR combine exome + genome into joint totals
        flags = variant_data.get("flags") or []
        if variant_data.get("joint"):
            block = variant_data["joint"]
            dataset_name = "joint"
            filters = block.get("filters") or []
            qc_pass = len(filters) == 0
            ac = int(block.get("ac") or 0)
            an = int(block.get("an") or 0)
            af = float(block.get("af")) if block.get("af") is not None else (ac / an if an > 0 else 0.0)
            hom = int(block.get("homozygote_count") or 0)
            grpmax = GnomadClient.compute_grpmax_af(block.get("populations"))
        else:
            ex = variant_data.get("exome")
            ge = variant_data.get("genome")
            blocks = [b for b in (ex, ge) if b]
            dataset_name = "joint" if len(blocks) == 2 else ("exome" if ex else "genome")
            # Pass if at least one contributing dataset passed QC (no filters)
            qc_pass = any(len(b.get("filters") or []) == 0 for b in blocks) if blocks else False
            ac = sum(int(b.get("ac") or 0) for b in blocks)
            an = sum(int(b.get("an") or 0) for b in blocks)
            af = (ac / an) if an > 0 else 0.0
            hom = sum(int(b.get("homozygote_count") or 0) for b in blocks)
            merged_pops: dict[str, dict[str, int | str]] = {}
            for b in blocks:
                for p in b.get("populations") or []:
                    pid = str(p.get("id") or "").lower()
                    if pid not in merged_pops:
                        merged_pops[pid] = {"id": pid, "ac": 0, "an": 0}
                    merged_pops[pid]["ac"] = int(merged_pops[pid]["ac"]) + int(p.get("ac") or 0)
                    merged_pops[pid]["an"] = int(merged_pops[pid]["an"]) + int(p.get("an") or 0)
            grpmax = GnomadClient.compute_grpmax_af(list(merged_pops.values()))
        if grpmax is None:
            grpmax = af

        an_ok = an >= min_an
        if mean_cov is not None:
            cov_ok = mean_cov >= min_coverage
        else:
            # If observed with high AN and no low-coverage flag, coverage is adequate
            cov_ok = an_ok and ("lcr" not in [f.lower() for f in flags]) and (not allele.in_vwfp1_homologous_region or an >= min_an)

        return PopulationFrequency(
            source="gnomAD_v4.1_graphql",
            version="v4.1",
            dataset=dataset_name,
            qc_pass=qc_pass,
            ac=ac,
            an=an,
            af=af,
            grpmax_af=grpmax,
            hom_count=hom,
            mean_coverage=mean_cov,
            coverage_adequate=cov_ok,
            an_adequate=an_ok,
            status="OBSERVED" if ac > 0 else "NOT_DETECTED",
            descriptive_af_lt_001=(af < 0.01),
        )

    def fetch_for_allele(self, allele: NormalizedAllele, *, online: bool = False) -> tuple[PopulationFrequency, str, str | None]:
        """Returns `(PopulationFrequency, fetch_status, error_message)`."""
        vid = self.allele_to_variant_id(allele)
        if vid is None:
            return allele.population_freq, "NO_GRCH38_COORDS", "Missing GRCh38 pos/ref/alt"

        v_cache_key = f"gnomad_v4_var:{vid}"
        c_cache_key = f"gnomad_v4_cov:12:{allele.grch38_pos}"
        var_payload: dict[str, Any] | None = None
        cov_payload: dict[str, Any] | None = None
        from_cache = False

        if self.store is not None:
            cached_v = self.store.cache_get(v_cache_key)
            if cached_v is not None:
                var_payload = cached_v.get("variant")
                from_cache = True
            cached_c = self.store.cache_get(c_cache_key)
            if cached_c is not None:
                cov_payload = cached_c.get("data")

        if not from_cache:
            if not online:
                return allele.population_freq, "DRY_RUN", None
            try:
                resp = self._graphql(self.VARIANT_QUERY, {"variantId": vid})
                if resp.get("errors") and not resp.get("data"):
                    return allele.population_freq, "HTTP_UNAVAILABLE", str(resp["errors"][0].get("message"))[:300]
                var_payload = (resp.get("data") or {}).get("variant")
                if self.store is not None:
                    self.store.cache_put(v_cache_key, "gnomad_v4_var", {"variant": var_payload})
            except Exception as exc:  # noqa: BLE001
                return allele.population_freq, "HTTP_UNAVAILABLE", str(exc)[:300]

        # Fetch site coverage when absent from gnomAD OR in VWFP1 homologous region
        need_cov = (var_payload is None) or allele.in_vwfp1_homologous_region
        if need_cov and cov_payload is None and online and allele.grch38_pos is not None:
            try:
                c_resp = self._graphql(self.COVERAGE_QUERY, {"start": allele.grch38_pos, "stop": allele.grch38_pos})
                cov_payload = c_resp.get("data")
                if self.store is not None and cov_payload is not None:
                    self.store.cache_put(c_cache_key, "gnomad_v4_cov", {"data": cov_payload})
            except Exception:  # noqa: BLE001
                cov_payload = None

        pop = self.parse_graphql_payload(
            allele,
            var_payload,
            cov_payload,
            min_coverage=self.min_coverage,
            min_an=self.min_an,
        )
        return pop, ("CACHED" if from_cache else "FETCHED"), None


def build_population_evidence_items(
    allele: NormalizedAllele,
    *,
    rule_set_id: RuleSetId,
) -> list[EvidenceItem]:
    """Deterministically convert PopulationFrequency into ACMG/ClinGen VWD VCEP items.

    Official ClinGen VWD VCEP v1.0 thresholds (verified from cspec.genome.network):
    - GN081 v1.0 (Type 2A/2B/2M AD): BA1 > 0.1, BS1 > 0.01, PM2_Supporting < 0.0001
    - GN090 v1.0 (Type 2N AR):       BA1 > 0.1, BS1 > 0.01, PM2_Supporting < 0.005
    - ACMG_AMP_2015_GENERIC:         BA1 > 0.05, PM2_Supporting < 0.0001 (candidate only)
    """
    pop = allele.population_freq
    if pop.status == "NOT_QUERIED":
        return []

    # Do not auto-score failed QC variants
    if pop.qc_pass is False:
        return []

    metric_af = pop.grpmax_af if pop.grpmax_af is not None else pop.af
    if metric_af is None:
        return []

    locator = (
        f"{pop.source}:{pop.version}:{pop.dataset} "
        f"(AC={pop.ac}, AN={pop.an}, AF={pop.af}, grpmax={pop.grpmax_af}, cov={pop.mean_coverage})"
    )

    if rule_set_id == "CLINGEN_VWD_GN081_V1_0":
        ba1_cut, bs1_cut, pm2_cut = 0.1, 0.01, 0.0001
    elif rule_set_id == "CLINGEN_VWD_GN090_V1_0":
        ba1_cut, bs1_cut, pm2_cut = 0.1, 0.01, 0.005
    else:
        ba1_cut, bs1_cut, pm2_cut = 0.05, None, 0.0001

    if metric_af > ba1_cut:
        return [
            EvidenceItem(
                evidence_id=f"GNOMAD_BA1_{allele.allele_key}",
                allele_key=allele.allele_key,
                category="POPULATION",
                code="BA1",
                direction="STANDALONE_BENIGN",
                strength="STANDALONE",
                dedup_entity_key=f"GNOMAD_POP:{allele.allele_key}",
                source_type="GNOMAD",
                source_locator=locator,
                verbatim_quote=f"grpmax/AF={metric_af:.6g} > BA1 cutoff {ba1_cut} ({rule_set_id})",
            )
        ]

    if bs1_cut is not None and metric_af > bs1_cut:
        return [
            EvidenceItem(
                evidence_id=f"GNOMAD_BS1_{allele.allele_key}",
                allele_key=allele.allele_key,
                category="POPULATION",
                code="BS1",
                direction="BENIGN",
                strength="STRONG",
                dedup_entity_key=f"GNOMAD_POP:{allele.allele_key}",
                source_type="GNOMAD",
                source_locator=locator,
                verbatim_quote=f"grpmax/AF={metric_af:.6g} > BS1 cutoff {bs1_cut} ({rule_set_id})",
            )
        ]

    if metric_af < pm2_cut:
        low_cov = (pop.coverage_adequate is False) or (pop.an_adequate is False)
        return [
            EvidenceItem(
                evidence_id=f"GNOMAD_PM2_{allele.allele_key}",
                allele_key=allele.allele_key,
                category="POPULATION",
                code="PM2_Supporting",
                direction="PATHOGENIC",
                strength="SUPPORTING",
                dedup_entity_key=f"GNOMAD_POP:{allele.allele_key}",
                source_type="GNOMAD",
                source_locator=locator,
                verbatim_quote=f"grpmax/AF={metric_af:.6g} < PM2_Supporting cutoff {pm2_cut} ({rule_set_id})",
                low_coverage_or_insufficient_an=low_cov,
            )
        ]

    return []


class GnomadSliceAdapter:
    """Query a local GRCh38 chr12 gnomAD v4 TSV/CSV slice with VWFP1 coverage checks."""

    def __init__(
        self,
        slice_path: Path,
        *,
        min_coverage: float = 20.0,
        min_an: int = 10000,
    ) -> None:
        self.slice_path = slice_path
        self.min_coverage = min_coverage
        self.min_an = min_an
        self._index: dict[str, dict[str, Any]] = {}
        if slice_path.exists():
            self._load()

    def _load(self) -> None:
        delim = "\t" if self.slice_path.suffix.lower() in {".tsv", ".txt"} else ","
        with self.slice_path.open("r", encoding="utf-8") as f:
            reader = csv.DictReader(f, delimiter=delim)
            for row in reader:
                chrom = str(row.get("chrom", "12")).replace("chr", "").strip()
                pos = str(row.get("pos", "")).strip()
                ref = str(row.get("ref", "")).strip().upper()
                alt = str(row.get("alt", "")).strip().upper()
                if pos and ref and alt:
                    key = f"GRCh38:chr{chrom}:{pos}:{ref}>{alt}"
                    self._index[key] = row

    def lookup(self, allele: NormalizedAllele) -> PopulationFrequency:
        row = self._index.get(allele.allele_key)
        if row is None:
            return PopulationFrequency(
                source="gnomAD_v4_chr12_slice",
                version="v4.1",
                dataset="joint",
                qc_pass=None,
                ac=0,
                an=None,
                af=0.0,
                coverage_adequate=False if allele.in_vwfp1_homologous_region else None,
                an_adequate=False if allele.in_vwfp1_homologous_region else None,
                status="NOT_DETECTED",
                descriptive_af_lt_001=True,
            )

        def _f(k: str) -> float | None:
            v = row.get(k)
            return float(v) if v not in (None, "", "NA") else None

        def _i(k: str) -> int | None:
            v = row.get(k)
            return int(float(v)) if v not in (None, "", "NA") else None

        qc_pass = str(row.get("filter", "")).strip().upper() == "PASS"
        ac = _i("ac")
        an = _i("an")
        af = _f("af")
        grpmax = _f("grpmax_af")
        hom = _i("nhomalt")
        cov = _f("mean_coverage")

        cov_ok = (cov is not None and cov >= self.min_coverage) if cov is not None else (not allele.in_vwfp1_homologous_region)
        an_ok = (an is not None and an >= self.min_an) if an is not None else False

        return PopulationFrequency(
            source="gnomAD_v4_chr12_slice",
            version=str(row.get("version") or "v4.1"),
            dataset="joint",
            qc_pass=qc_pass,
            ac=ac,
            an=an,
            af=af,
            grpmax_af=grpmax,
            hom_count=hom,
            mean_coverage=cov,
            coverage_adequate=cov_ok,
            an_adequate=an_ok,
            status="OBSERVED" if (ac is not None and ac > 0) else "NOT_DETECTED",
            descriptive_af_lt_001=(af < 0.01) if af is not None else None,
        )
