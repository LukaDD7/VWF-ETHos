"""Focused regression coverage for Phase 4 HTTP classifications and predictor slicing."""

from __future__ import annotations

import csv
import json
import socket
import sys
import urllib.error
from io import BytesIO
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pytest

from vwf_agent.adapters.fulltext_slicer import fetch_epmc_fulltext_xml
from vwf_agent.adapters.predictors import PredictorSliceAdapter
from vwf_agent.schemas import NormalizedAllele
from scripts.build_predictor_slice import _query_hgvs
from scripts.build_predictor_slice import (
    REQUIRED_COLUMNS,
    _myvariant_query,
    extract_myvariant_scores,
    extract_spliceai_max,
    write_slice,
)


@pytest.mark.parametrize(
    ("code", "expected"),
    [
        (404, "NOT_OPEN_ACCESS_404"),
        (403, "FORBIDDEN_403"),
        (429, "RATE_LIMIT_429"),
        (500, "SERVER_ERROR_5XX"),
        (503, "SERVER_ERROR_5XX"),
    ],
)
def test_epmc_http_statuses_are_classified_precisely(
    monkeypatch: pytest.MonkeyPatch, code: int, expected: str
) -> None:
    calls: list[int] = []

    def fail(*_args: object, **_kwargs: object) -> None:
        calls.append(code)
        raise urllib.error.HTTPError("https://example.test", code, "test", None, None)

    monkeypatch.setattr("vwf_agent.adapters.fulltext_slicer.urllib.request.urlopen", fail)
    monkeypatch.setattr("vwf_agent.adapters.fulltext_slicer.time.sleep", lambda _delay: None)
    _, status, _ = fetch_epmc_fulltext_xml("PMC123", online=True, max_attempts=2, base_backoff_seconds=0)
    assert status == expected
    assert len(calls) == (2 if code in {429, 500, 503} else 1)


@pytest.mark.parametrize(
    ("error", "expected"),
    [
        (TimeoutError("timed out"), "TIMEOUT_OR_NETWORK"),
        (socket.timeout("timed out"), "TIMEOUT_OR_NETWORK"),
        (urllib.error.URLError("offline"), "TIMEOUT_OR_NETWORK"),
    ],
)
def test_epmc_timeout_and_network_errors_are_classified(
    monkeypatch: pytest.MonkeyPatch, error: Exception, expected: str
) -> None:
    monkeypatch.setattr(
        "vwf_agent.adapters.fulltext_slicer.urllib.request.urlopen",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(error),
    )
    monkeypatch.setattr("vwf_agent.adapters.fulltext_slicer.time.sleep", lambda _delay: None)
    _, status, _ = fetch_epmc_fulltext_xml("PMC123", online=True, max_attempts=1)
    assert status == expected


def test_epmc_oversized_xml_is_classified(monkeypatch: pytest.MonkeyPatch) -> None:
    response = BytesIO(b"<article>oversize</article>")
    response.status = 200
    response.headers = {"Content-Type": "application/xml"}
    response.__enter__ = lambda: response
    response.__exit__ = lambda *_args: None
    monkeypatch.setattr(
        "vwf_agent.adapters.fulltext_slicer.urllib.request.urlopen",
        lambda *_args, **_kwargs: response,
    )
    _, status, _ = fetch_epmc_fulltext_xml("PMC123", online=True, max_bytes=8)
    assert status == "XML_TOO_LARGE"


def test_myvariant_scores_require_exact_returned_allele_and_preserve_missing_as_na() -> None:
    payload = {
        "chrom": "12",
        "hg38": {"start": 100, "end": 100},
        "vcf": {"position": "100", "ref": "G", "alt": "A"},
        "dbnsfp": {
            "revel": {"score": 0.75},
            "alphamissense": {"score": 0.22},
            "cadd": {"phred": 23.1},
        },
    }
    assert extract_myvariant_scores(payload, chrom="12", pos=100, ref="G", alt="A") == {
        "revel": 0.75,
        "alphamissense": 0.22,
        "cadd_phred": 23.1,
    }
    assert extract_myvariant_scores(payload, chrom="12", pos=100, ref="G", alt="T") == {
        "revel": None,
        "alphamissense": None,
        "cadd_phred": None,
    }
    payload["dbnsfp"]["revel"] = {}
    assert extract_myvariant_scores(payload, chrom="12", pos=100, ref="G", alt="A")["revel"] is None


def test_spliceai_max_uses_complete_matching_vwf_quartet() -> None:
    payload = [{
        "assembly_name": "GRCh38",
        "seq_region_name": "12",
        "start": 100,
        "end": 100,
        "allele_string": "G/A",
        "transcript_consequences": [
            {
                "gene_symbol": "VWF",
                "variant_allele": "A",
                "spliceai": {"DS_AG": 0.2, "DS_AL": 0.05, "DS_DG": 0.4, "DS_DL": 0.1},
            },
            {
                "gene_symbol": "OTHER",
                "variant_allele": "A",
                "spliceai": {"DS_AG": 0.99, "DS_AL": 0.99, "DS_DG": 0.99, "DS_DL": 0.99},
            },
            {
                "gene_symbol": "VWF",
                "variant_allele": "T",
                "spliceai": {"DS_AG": 0.88, "DS_AL": 0.1, "DS_DG": 0.1, "DS_DL": 0.1},
            },
        ]
    }]
    assert extract_spliceai_max(
        payload,
        expected_alt="A",
        expected_chrom="12",
        expected_start=100,
        expected_end=100,
        expected_allele_string="G/A",
    ) == 0.4
    payload[0]["transcript_consequences"][0]["spliceai"].pop("DS_DL")
    assert extract_spliceai_max(
        payload,
        expected_alt="A",
        expected_chrom="12",
        expected_start=100,
        expected_end=100,
        expected_allele_string="G/A",
    ) is None


def test_indel_query_builders_preserve_validated_vcf_coordinates() -> None:
    deletion = {"chrom": "12", "pos": 6018860, "ref": "ACTC", "alt": "A"}
    duplication = {"chrom": "12", "pos": 6018737, "ref": "T", "alt": "TGTC"}
    assert _query_hgvs(deletion) == "6018861_6018863del"
    assert _query_hgvs(duplication) == "6018737_6018738insGTC"


def test_predictor_tsv_round_trips_through_adapter(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    rows = [
        {"chrom": "12", "pos": 100, "ref": "G", "alt": "A", "revel": 0.8, "spliceai_max": 0.5, "alphamissense": None, "cadd_phred": 22.0},
        {"chrom": "12", "pos": 200, "ref": "ACTC", "alt": "A", "revel": None, "spliceai_max": 0.1, "alphamissense": 0.4, "cadd_phred": None},
    ]
    outcomes = {
        "one": {"canonical_hgvs_c": "c.1G>A", "myvariant": {"status": "MATCHED", "http_status_code": 200}, "ensembl_vep_spliceai": {"status": "MATCHED", "http_status_code": 200}},
        "two": {"canonical_hgvs_c": "c.2_4del", "myvariant": {"status": "NO_SCORE", "http_status_code": 200}, "ensembl_vep_spliceai": {"status": "MATCHED", "http_status_code": 200}},
    }
    variants = [
        {"allele_key": "one", "canonical_hgvs_c": "c.1G>A", "clinvar_grch38_coordinates": rows[0]},
        {"allele_key": "two", "canonical_hgvs_c": "c.2_4del", "clinvar_grch38_coordinates": rows[1]},
    ]
    output = tmp_path / "predictors.tsv"
    metadata_path = tmp_path / "predictors.meta.json"
    monkeypatch.setattr("scripts.build_predictor_slice.OUTPUT", output)
    monkeypatch.setattr("scripts.build_predictor_slice.METADATA", metadata_path)
    write_slice(rows, outcomes, variants)
    with output.open(encoding="utf-8", newline="") as handle:
        parsed = csv.DictReader(handle, delimiter="\t")
        assert tuple(parsed.fieldnames or ()) == REQUIRED_COLUMNS
    adapter = PredictorSliceAdapter(output)
    first = adapter.lookup(NormalizedAllele(allele_key="one", grch38_chrom="12", grch38_pos=100, grch38_ref="G", grch38_alt="A"))
    second = adapter.lookup(NormalizedAllele(allele_key="two", grch38_chrom="12", grch38_pos=200, grch38_ref="ACTC", grch38_alt="A"))
    assert (first.revel, first.spliceai_max, first.alphamissense, first.cadd_phred) == (0.8, 0.5, None, 22.0)
    assert (second.revel, second.spliceai_max, second.alphamissense, second.cadd_phred) == (None, 0.1, 0.4, None)
    metadata = json.loads(metadata_path.read_text())
    assert metadata["variant_count"] == 2
    assert metadata["score_column_missing_counts"]["revel"] == 1
