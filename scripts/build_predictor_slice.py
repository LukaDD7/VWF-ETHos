#!/usr/bin/env python3
"""Build the Exon 28 pilot's exact-key local predictor slice."""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import math
import socket
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SOURCE = PROJECT_ROOT / "outputs/pilot_exon28_e2e_live50_v2_gate_replay_retry2/e2e_audit_summary.json"
OUTPUT = PROJECT_ROOT / "data/predictors/vwf_exon28_pilot50_predictors.tsv"
METADATA = PROJECT_ROOT / "data/predictors/vwf_exon28_pilot50_predictors.meta.json"
MYVARIANT_BASE = "https://myvariant.info/v1/variant"
ENSEMBL_VEP_BASE = "https://rest.ensembl.org/vep/human"
REQUIRED_COLUMNS = ("chrom", "pos", "ref", "alt", "revel", "spliceai_max", "alphamissense", "cadd_phred")
SPLICEAI_FIELDS = ("DS_AG", "DS_AL", "DS_DG", "DS_DL")
MAX_ATTEMPTS = 3
TIMEOUT_SECONDS = 15.0


class _PacedRequests:
    def __init__(self, interval_seconds: float = 0.18) -> None:
        self.interval_seconds = interval_seconds
        self._lock = threading.Lock()
        self._last_start = 0.0

    def wait(self) -> None:
        with self._lock:
            delay = self.interval_seconds - (time.monotonic() - self._last_start)
            if delay > 0:
                time.sleep(delay)
            self._last_start = time.monotonic()


def _number(value: Any) -> float | None:
    if isinstance(value, dict):
        value = value.get("score")
    if value is None or value == "" or value == ".":
        return None
    try:
        score = float(value)
    except (TypeError, ValueError):
        return None
    return score if math.isfinite(score) else None


def _normal_allele(value: Any) -> str:
    return str(value).strip().upper()


def myvariant_vcf_matches(
    payload: dict[str, Any], *, chrom: str, pos: int, ref: str, alt: str
) -> bool:
    vcf = payload.get("vcf")
    if not isinstance(vcf, dict):
        return False
    returned_pos = vcf.get("position", payload.get("hg38", {}).get("start"))
    return (
        str(returned_pos) == str(pos)
        and _normal_allele(vcf.get("ref")) == ref.upper()
        and _normal_allele(vcf.get("alt")) == alt.upper()
        and _normal_allele(payload.get("chrom", chrom)) == chrom.removeprefix("chr").upper()
    )


def extract_myvariant_scores(
    payload: dict[str, Any], *, chrom: str, pos: int, ref: str, alt: str
) -> dict[str, float | None]:
    """Extract scores only if MyVariant's GRCh38 VCF key exactly matches."""
    missing = {"revel": None, "alphamissense": None, "cadd_phred": None}
    if not myvariant_vcf_matches(payload, chrom=chrom, pos=pos, ref=ref, alt=alt):
        return missing

    dbnsfp = payload.get("dbnsfp") if isinstance(payload.get("dbnsfp"), dict) else {}
    revel = dbnsfp.get("revel") if isinstance(dbnsfp.get("revel"), dict) else {}
    alphamissense = dbnsfp.get("alphamissense") if isinstance(dbnsfp.get("alphamissense"), dict) else {}
    cadd = dbnsfp.get("cadd") if isinstance(dbnsfp.get("cadd"), dict) else {}
    return {
        "revel": _number(revel.get("score")),
        "alphamissense": _number(alphamissense.get("score")),
        "cadd_phred": _number(cadd.get("phred")),
    }


def extract_spliceai_max(
    payload: Any,
    *,
    expected_alt: str,
    gene_symbol: str = "VWF",
    expected_chrom: str | None = None,
    expected_start: int | None = None,
    expected_end: int | None = None,
    expected_allele_string: str | None = None,
) -> float | None:
    """Return the maximum complete VWF SpliceAI DS quartet for the exact allele."""
    records = payload if isinstance(payload, list) else [payload]
    maxima: list[float] = []
    for record in records:
        if not isinstance(record, dict):
            continue
        if expected_chrom is not None and _normal_allele(record.get("seq_region_name")) != expected_chrom.removeprefix("chr").upper():
            continue
        if expected_start is not None and record.get("start") != expected_start:
            continue
        if expected_end is not None and record.get("end") != expected_end:
            continue
        if expected_allele_string is not None and _normal_allele(record.get("allele_string")) != expected_allele_string.upper():
            continue
        if record.get("assembly_name") not in {None, "GRCh38"}:
            continue
        for consequence in record.get("transcript_consequences", []):
            if not isinstance(consequence, dict):
                continue
            if consequence.get("gene_symbol") != gene_symbol:
                continue
            if _normal_allele(consequence.get("variant_allele")) != expected_alt.upper():
                continue
            spliceai = consequence.get("spliceai")
            if not isinstance(spliceai, dict):
                continue
            values = [_number(spliceai.get(field)) for field in SPLICEAI_FIELDS]
            if all(value is not None for value in values):
                maxima.append(max(value for value in values if value is not None))
    return max(maxima) if maxima else None


def _http_json(
    url: str,
    *,
    method: str = "GET",
    body: bytes | None = None,
    headers: dict[str, str] | None = None,
    pacer: _PacedRequests | None = None,
) -> tuple[Any | None, int | None, str | None]:
    request_headers = {"Accept": "application/json", "User-Agent": "vwf-variant-agent/0.1 (predictor slice)"}
    if headers:
        request_headers.update(headers)
    for attempt in range(MAX_ATTEMPTS):
        if pacer is not None:
            pacer.wait()
        request = urllib.request.Request(url, data=body, headers=request_headers, method=method)
        try:
            with urllib.request.urlopen(request, timeout=TIMEOUT_SECONDS) as response:
                return json.load(response), response.status, None
        except urllib.error.HTTPError as error:
            status = error.code
            error.close()
            if status not in {429, 500, 502, 503, 504} or attempt == MAX_ATTEMPTS - 1:
                return None, status, "HTTP_ERROR"
            time.sleep(0.5 * (2**attempt))
        except (TimeoutError, socket.timeout, ConnectionError, urllib.error.URLError):
            if attempt == MAX_ATTEMPTS - 1:
                return None, None, "TIMEOUT_OR_NETWORK"
            time.sleep(0.5 * (2**attempt))
        except (json.JSONDecodeError, UnicodeDecodeError):
            return None, None, "INVALID_JSON"
    return None, None, "RETRIES_EXHAUSTED"


def _query_hgvs(coordinate: dict[str, Any]) -> str | None:
    pos = int(coordinate["pos"])
    ref = str(coordinate["ref"]).upper()
    alt = str(coordinate["alt"]).upper()
    if len(ref) == len(alt) == 1:
        return f"{pos}{ref}>{alt}"
    if len(ref) > len(alt) and ref.startswith(alt):
        return f"{pos + 1}_{pos + len(ref) - len(alt)}del"
    if len(alt) > len(ref) and alt.startswith(ref):
        return f"{pos}_{pos + 1}ins{alt[len(ref):]}"
    return None


def _myvariant_query(
    coordinate: dict[str, Any], pacer: _PacedRequests
) -> tuple[dict[str, float | None], dict[str, Any]]:
    chrom = str(coordinate["chrom"]).removeprefix("chr")
    pos = int(coordinate["pos"])
    ref = str(coordinate["ref"]).upper()
    alt = str(coordinate["alt"]).upper()
    hgvs = _query_hgvs(coordinate)
    if hgvs is None:
        return {"revel": None, "alphamissense": None, "cadd_phred": None}, {
            "status": "UNSUPPORTED_VCF_ALLELE_SHAPE", "http_status_code": None
        }
    variant = urllib.parse.quote(f"chr{chrom}:g.{hgvs}", safe="")
    fields = "hg38,chrom,vcf,dbnsfp.revel.score,dbnsfp.alphamissense.score,dbnsfp.cadd.phred"
    url = f"{MYVARIANT_BASE}/{variant}?assembly=hg38&fields={urllib.parse.quote(fields, safe=',.')}"
    payload, status, error = _http_json(url, pacer=pacer)
    if not isinstance(payload, dict):
        return {"revel": None, "alphamissense": None, "cadd_phred": None}, {
            "status": error or "NO_RECORD", "http_status_code": status, "query_hgvs": f"chr{chrom}:g.{hgvs}"
        }
    if not isinstance(payload.get("vcf"), dict):
        return {"revel": None, "alphamissense": None, "cadd_phred": None}, {
            "status": "NO_EXACT_VCF_ALLELE", "http_status_code": status, "query_hgvs": f"chr{chrom}:g.{hgvs}"
        }
    if not myvariant_vcf_matches(payload, chrom=chrom, pos=pos, ref=ref, alt=alt):
        return {"revel": None, "alphamissense": None, "cadd_phred": None}, {
            "status": "RETURNED_VCF_ALLELE_MISMATCH", "http_status_code": status, "query_hgvs": f"chr{chrom}:g.{hgvs}"
        }
    scores = extract_myvariant_scores(payload, chrom=chrom, pos=pos, ref=ref, alt=alt)
    return scores, {
        "status": "MATCHED" if any(score is not None for score in scores.values()) else "NO_EXACT_SCORE_FIELDS",
        "http_status_code": status,
        "query_hgvs": f"chr{chrom}:g.{hgvs}",
        "exact_vcf_allele_match": True,
    }


def _vep_hgvs(coordinate: dict[str, Any]) -> str:
    chrom = str(coordinate["chrom"]).removeprefix("chr")
    if chrom != "12":
        raise ValueError(f"Unsupported GRCh38 chromosome: {chrom}")
    accession = "NC_000012.12"
    coordinate_hgvs = _query_hgvs(coordinate)
    if coordinate_hgvs is None:
        raise ValueError("Unsupported GRCh38 indel normalization")
    return f"{accession}:g.{coordinate_hgvs}"


def _spliceai_query(
    coordinate: dict[str, Any], pacer: _PacedRequests
) -> tuple[float | None, dict[str, Any]]:
    hgvs = _vep_hgvs(coordinate)
    encoded = urllib.parse.quote(hgvs, safe="")
    url = f"{ENSEMBL_VEP_BASE}/hgvs/{encoded}?SpliceAI=1&refseq=1"
    payload, status, error = _http_json(url, headers={"Content-Type": "application/json"}, pacer=pacer)
    if payload is None:
        return None, {"status": error or "NO_RECORD", "http_status_code": status, "query_hgvs": hgvs}
    ref = str(coordinate["ref"]).upper()
    alt = str(coordinate["alt"]).upper()
    expected_alt = "-" if len(ref) > len(alt) else alt[len(ref):] if len(alt) > len(ref) else alt
    pos = int(coordinate["pos"])
    deleted = len(ref) - len(alt)
    inserted = len(alt) - len(ref)
    if deleted > 0:
        expected_start = pos + 1
        expected_end = pos + deleted
        expected_allele_string = f"{ref[len(alt):]}/-"
    elif inserted > 0:
        expected_start = pos + 1
        expected_end = pos
        expected_allele_string = f"-/{alt[len(ref):]}"
    else:
        expected_start = pos
        expected_end = pos
        expected_allele_string = f"{ref}/{alt}"
    score = extract_spliceai_max(
        payload,
        expected_alt=expected_alt,
        expected_chrom=str(coordinate["chrom"]),
        expected_start=expected_start,
        expected_end=expected_end,
        expected_allele_string=expected_allele_string,
    )
    return score, {
        "status": "MATCHED" if score is not None else "NO_COMPLETE_VWF_DS_QUARTET",
        "http_status_code": status,
        "query_hgvs": hgvs,
    }


def build_rows(
    variants: list[dict[str, Any]],
    *,
    myvariant_query: Any = _myvariant_query,
    spliceai_query: Any = _spliceai_query,
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """Fetch all provider fields for the variants in one cached-audit summary."""
    for variant in variants:
        coordinates = variant.get("clinvar_grch38_coordinates") or {}
        if not all(coordinates.get(field) is not None for field in ("chrom", "pos", "ref", "alt")):
            raise ValueError(f"Missing validated GRCh38 coordinate for {variant['canonical_hgvs_c']}")
    myvariant_pacer = _PacedRequests()
    vep_pacer = _PacedRequests()
    rows: list[dict[str, Any]] = []
    outcomes: dict[str, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        futures = {}
        for variant in variants:
            coordinate = variant["clinvar_grch38_coordinates"]
            key = variant["allele_key"]
            futures[key] = (
                variant,
                executor.submit(myvariant_query, coordinate, myvariant_pacer),
                executor.submit(spliceai_query, coordinate, vep_pacer),
            )
        for key, (variant, myvariant_future, spliceai_future) in futures.items():
            coordinate = variant["clinvar_grch38_coordinates"]
            try:
                myvariant_scores, myvariant_result = myvariant_future.result(timeout=TIMEOUT_SECONDS * MAX_ATTEMPTS + 5)
            except concurrent.futures.TimeoutError:
                myvariant_scores = {"revel": None, "alphamissense": None, "cadd_phred": None}
                myvariant_result = {"status": "CLIENT_DEADLINE_EXCEEDED", "http_status_code": None}
            try:
                spliceai_score, spliceai_result = spliceai_future.result(timeout=TIMEOUT_SECONDS * MAX_ATTEMPTS + 5)
            except concurrent.futures.TimeoutError:
                spliceai_score = None
                spliceai_result = {"status": "CLIENT_DEADLINE_EXCEEDED", "http_status_code": None}
            row = {
                "chrom": str(coordinate["chrom"]).removeprefix("chr"),
                "pos": int(coordinate["pos"]),
                "ref": str(coordinate["ref"]).upper(),
                "alt": str(coordinate["alt"]).upper(),
                "revel": myvariant_scores["revel"],
                "spliceai_max": spliceai_score,
                "alphamissense": myvariant_scores["alphamissense"],
                "cadd_phred": myvariant_scores["cadd_phred"],
            }
            rows.append(row)
            outcomes[key] = {
                "canonical_hgvs_c": variant["canonical_hgvs_c"],
                "coordinates": {name: row[name] for name in ("chrom", "pos", "ref", "alt")},
                "myvariant": myvariant_result,
                "ensembl_vep_spliceai": spliceai_result,
            }
    return rows, outcomes


def load_cached_provider_results(
    variants: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """Reuse completed provider queries after checking every HGVS and TSV key."""
    metadata = json.loads(METADATA.read_text(encoding="utf-8"))
    with OUTPUT.open("r", encoding="utf-8", newline="") as handle:
        cached_rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(cached_rows) != len(variants):
        raise ValueError("Existing predictor slice does not have the requested 50 rows")
    rows_by_key = {
        (
            str(row["chrom"]).removeprefix("chr"),
            int(row["pos"]),
            str(row["ref"]).upper(),
            str(row["alt"]).upper(),
        ): row
        for row in cached_rows
    }
    provider_outcomes = metadata["per_variant_provider_outcomes"]
    score_columns = ("revel", "spliceai_max", "alphamissense", "cadd_phred")
    rows: list[dict[str, Any]] = []
    outcomes: dict[str, dict[str, Any]] = {}
    for variant in variants:
        key = variant["allele_key"]
        coordinates = variant["clinvar_grch38_coordinates"]
        coordinate_key = (
            str(coordinates["chrom"]).removeprefix("chr"),
            int(coordinates["pos"]),
            str(coordinates["ref"]).upper(),
            str(coordinates["alt"]).upper(),
        )
        cached_outcome = provider_outcomes[key]
        if cached_outcome["coordinates"] != {
            "chrom": coordinate_key[0],
            "pos": coordinate_key[1],
            "ref": coordinate_key[2],
            "alt": coordinate_key[3],
        }:
            raise ValueError(f"Cached predictor provider coordinates differ for {variant['canonical_hgvs_c']}")
        if cached_outcome["myvariant"].get("query_hgvs") != f"chr{coordinate_key[0]}:g.{_query_hgvs(coordinates)}":
            raise ValueError(f"Cached MyVariant HGVS differs for {variant['canonical_hgvs_c']}")
        if cached_outcome["ensembl_vep_spliceai"].get("query_hgvs") != _vep_hgvs(coordinates):
            raise ValueError(f"Cached Ensembl VEP HGVS differs for {variant['canonical_hgvs_c']}")
        raw_row = rows_by_key[coordinate_key]
        row = {
            "chrom": coordinate_key[0],
            "pos": coordinate_key[1],
            "ref": coordinate_key[2],
            "alt": coordinate_key[3],
        }
        row.update({field: _number(raw_row[field]) for field in score_columns})
        rows.append(row)
        outcomes[key] = cached_outcome
    return rows, outcomes


def write_slice(
    rows: list[dict[str, Any]],
    outcomes: dict[str, dict[str, Any]],
    variants: list[dict[str, Any]],
) -> dict[str, Any]:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=REQUIRED_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row[field] if row[field] is not None else "NA" for field in REQUIRED_COLUMNS})
    score_columns = ("revel", "spliceai_max", "alphamissense", "cadd_phred")
    hit_counts = {field: sum(row[field] is not None for row in rows) for field in score_columns}
    missing_counts = {field: len(rows) - hit_counts[field] for field in score_columns}
    indels = []
    for index, variant in enumerate(variants):
        coordinates = variant["clinvar_grch38_coordinates"]
        if len(str(coordinates["ref"])) != len(str(coordinates["alt"])):
            outcome = outcomes[variant["allele_key"]]
            indels.append({
                "canonical_hgvs_c": variant["canonical_hgvs_c"],
                "coordinates": coordinates,
                "myvariant_status": outcome["myvariant"]["status"],
                "spliceai_status": outcome["ensembl_vep_spliceai"]["status"],
                "scores": {field: rows[index][field] for field in score_columns},
            })
    unmatched = []
    for index, variant in enumerate(variants):
        missing = [field for field in score_columns if rows[index][field] is None]
        if missing:
            outcome = outcomes[variant["allele_key"]]
            unmatched.append({
                "canonical_hgvs_c": variant["canonical_hgvs_c"],
                "allele_key": variant["allele_key"],
                "myvariant_status": outcome["myvariant"]["status"],
                "spliceai_status": outcome["ensembl_vep_spliceai"]["status"],
                "missing_columns": missing,
            })
    metadata = {
        "assembly": "GRCh38 / hg38",
        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z"),
        "source_urls": {
            "myvariant_info": f"{MYVARIANT_BASE}/<chrN:g.HGVS>?assembly=hg38&fields=hg38,chrom,vcf,dbnsfp.revel.score,dbnsfp.alphamissense.score,dbnsfp.cadd.phred",
            "ensembl_vep": f"{ENSEMBL_VEP_BASE}/hgvs/<NC_000012.12:g.HGVS>?SpliceAI=1&refseq=1",
        },
        "request_parameters": {"timeout_seconds": TIMEOUT_SECONDS, "max_attempts": MAX_ATTEMPTS},
        "field_mapping_rules": {
            "revel": "MyVariant.info dbnsfp.revel.score after exact returned GRCh38 VCF key match",
            "alphamissense": "MyVariant.info dbnsfp.alphamissense.score after exact returned GRCh38 VCF key match",
            "cadd_phred": "MyVariant.info dbnsfp.cadd.phred after exact returned GRCh38 VCF key match",
            "spliceai_max": "Maximum DS_AG, DS_AL, DS_DG, DS_DL from a complete Ensembl VEP VWF transcript quartet for the exact alternate allele",
            "missing_scores": "NA when a score is absent or an exact provider allele cannot be verified",
            "indels": "Construct genomic HGVS from the audit's validated GRCh38 VCF allele and validate the returned VCF position, REF and ALT",
            "query_failures": "All retry attempts and terminal HTTP status/error type are captured in per-variant provider outcomes",
        },
        "variant_count": len(rows),
        "provider_results_reused_without_http": False,
        "score_column_hit_counts": hit_counts,
        "score_column_missing_counts": missing_counts,
        "unmatched_or_inapplicable_variants": unmatched,
        "indel_applicability": {
            "variants": indels,
            "note": "Indel scores appear only when the provider returns the exact validated VCF allele and the required score fields.",
        },
        "per_variant_provider_outcomes": outcomes,
        "variant_provider_query_count": 2 * len(outcomes),
        "llm_calls": 0,
    }
    METADATA.write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return metadata


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--reuse-existing-provider-results",
        action="store_true",
        help="Reuse the existing exact-coordinate TSV and provider query metadata without HTTP requests",
    )
    args = parser.parse_args()
    summary = json.loads(SOURCE.read_text(encoding="utf-8"))
    variants = summary["variants"]
    if len(variants) != 50:
        raise ValueError(f"Expected 50 retry2 variants, found {len(variants)}")
    if args.reuse_existing_provider_results:
        rows, outcomes = load_cached_provider_results(variants)
    else:
        rows, outcomes = build_rows(variants)
    metadata = write_slice(rows, outcomes, variants)
    metadata["provider_results_reused_without_http"] = args.reuse_existing_provider_results
    METADATA.write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "tsv": str(OUTPUT.relative_to(PROJECT_ROOT)),
        "variant_count": metadata["variant_count"],
        "score_column_hit_counts": metadata["score_column_hit_counts"],
        "score_column_missing_counts": metadata["score_column_missing_counts"],
        "indel_applicability": metadata["indel_applicability"],
        "variant_provider_query_count": metadata["variant_provider_query_count"],
        "llm_calls": metadata["llm_calls"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
