"""Phase 3 audit tests for environment, extraction, predictors, and orchestration."""

from __future__ import annotations

import json
import os
import sys
import urllib.error
from pathlib import Path
from types import SimpleNamespace

import pytest
from vwf_agent.adapters.clinvar_gnomad import ClinVarAdapter, GnomadClient
from vwf_agent.adapters.fulltext_slicer import fetch_epmc_fulltext_xml, slice_fulltext_xml_for_allele
from vwf_agent.adapters.predictors import (
    PredictorScores,
    PredictorSliceAdapter,
    build_predictor_evidence_items,
)
from vwf_agent.env_loader import load_dotenv_if_present
from vwf_agent.llm_extractor import (
    ExtractionBundle,
    extract_from_text_with_llm,
    prepare_bundle_for_06a,
    verify_extraction_bundle,
)
from vwf_agent.normalize import normalize_allele
from vwf_agent.orchestrator import (
    EndToEndConfig,
    _apply_held_pp4_review,
    _apply_held_evidence_review,
    _allele_with_clinvar_coordinates,
    _fetch_fulltext_with_run_negative_cache,
    _matched_fulltext_hits,
    run_end_to_end_pilot,
)
from vwf_agent.rules_06a import evaluate_06a
from vwf_agent.schemas import (
    CaseFamilyRecord,
    EvidenceItem,
    GatewayRouteSpec,
    LabMeasurement,
    MultimerResult,
)
from vwf_agent.store import CheckpointStore

PROJECT_ROOT = Path(__file__).resolve().parents[1]


def _evidence(
    *,
    evidence_id: str,
    allele_key: str,
    code: str,
    quote: str,
    category: str = "FUNCTIONAL",
    source_locator: str = "",
) -> EvidenceItem:
    return EvidenceItem(
        evidence_id=evidence_id,
        allele_key=allele_key,
        category=category,  # type: ignore[arg-type]
        code=code,
        direction="PATHOGENIC",
        strength="SUPPORTING",
        dedup_entity_key=f"ENTITY:{evidence_id}",
        source_type="ORIGINAL_PAPER",
        source_pmid="12345678",
        source_locator=source_locator,
        verbatim_quote=quote,
    )


def test_env_loader_does_not_override_shell_env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("SHELL_VALUE", "from-shell")
    dotenv = tmp_path / ".env"
    dotenv.write_text(
        "# ignored\nSHELL_VALUE=from-file\nVWF_LLM_BASE_URL=\"https://gateway.example/v1\"\n"
        "PUBMED_API_KEY='local-key'\ninvalid line\n",
        encoding="utf-8",
    )

    loaded = load_dotenv_if_present(dotenv)

    assert loaded == ["VWF_LLM_BASE_URL", "PUBMED_API_KEY"]
    assert "from-file" not in loaded
    assert os.environ["SHELL_VALUE"] == "from-shell"
    assert os.environ["VWF_LLM_BASE_URL"] == "https://gateway.example/v1"
    assert os.environ["PUBMED_API_KEY"] == "local-key"


def test_llm_verifier_rejects_hallucinated_quote_and_wrong_allele_and_deterministic_codes() -> None:
    target = "NM_000552.5:c.3797C>A"
    passage = "Patient 12 carried heterozygous c.3797C>A with reduced VWF:RCo."
    accepted = _evidence(
        evidence_id="accepted",
        allele_key=target,
        code="PS4",
        quote="Patient 12 carried heterozygous c.3797C>A",
    )
    wrong_allele = _evidence(
        evidence_id="wrong-allele",
        allele_key="NM_000552.5:c.3797C>T",
        code="PS4",
        quote="Patient 12 carried heterozygous c.3797C>A",
    )
    hallucinated = _evidence(
        evidence_id="hallucinated",
        allele_key=target,
        code="PS3",
        quote="The variant causes severe platelet binding and a 90% reduction in secretion.",
    )
    deterministic = _evidence(
        evidence_id="deterministic",
        allele_key=target,
        code="PP3_Supporting",
        quote="Patient 12 carried heterozygous c.3797C>A",
    )
    database_label = _evidence(
        evidence_id="database-label",
        allele_key=target,
        code="CLINVAR_SCV",
        quote="Patient 12 carried heterozygous c.3797C>A",
        category="DATABASE_LABEL",
    )
    valid_case = CaseFamilyRecord(
        case_uid="CASE-1",
        cohort_id="paper-cohort",
        allele_keys=[target],
        source_pmid="12345678",
        source_locator="",
    )
    missing_pmid_case = CaseFamilyRecord(
        case_uid="CASE-2",
        cohort_id="paper-cohort",
        allele_keys=[target],
        source_pmid=None,
        source_locator="Table 1 row 2",
    )
    wrong_allele_case = CaseFamilyRecord(
        case_uid="CASE-3",
        cohort_id="paper-cohort",
        allele_keys=["NM_000552.5:c.3797C>T"],
        source_pmid="12345678",
        source_locator="Table 1 row 3",
    )

    verified, warnings = verify_extraction_bundle(
        ExtractionBundle(
            source_pmid="12345678",
            evidence_items=[accepted, wrong_allele, hallucinated, deterministic, database_label],
            cases=[valid_case, missing_pmid_case, wrong_allele_case],
        ),
        target_allele_key=target,
        passage_text=passage,
        source_locator="PMC1234567 | Table 1 | row#1",
    )

    assert [item.evidence_id for item in verified.evidence_items] == ["accepted"]
    assert verified.evidence_items[0].source_locator == "PMC1234567 | Table 1 | row#1"
    assert [case.case_uid for case in verified.cases] == ["CASE-1"]
    assert any("ALLELE_KEY_MISMATCH" in warning for warning in warnings)
    assert any("VERBATIM_QUOTE_NOT_SUPPORTED_BY_PASSAGE" in warning for warning in warnings)
    assert any("DETERMINISTIC_CRITERION_OWNED_BY_ADAPTER" in warning for warning in warnings)
    assert any("DATABASE_LABEL_NOT_EXTRACTABLE" in warning for warning in warnings)
    assert any("MISSING_SOURCE_PMID" in warning for warning in warnings)
    assert any("TARGET_ALLELE_NOT_LISTED" in warning for warning in warnings)


def test_llm_schema_repair_retry_records_both_receipts_and_never_uses_dashscope(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("VWF_LLM_BASE_URL", "https://api.dashscope.example/v1")
    with pytest.raises(ValueError, match="POLICY_VIOLATION"):
        GatewayRouteSpec.from_env()

    monkeypatch.setenv("VWF_LLM_BASE_URL", "https://gateway.example/v1")
    monkeypatch.setenv("VWF_LLM_MODEL", "deepseek-v4.1-flash")
    monkeypatch.setenv("VWF_LLM_API_KEY_ENV", "TEST_LLM_KEY")
    monkeypatch.setenv("TEST_LLM_KEY", "unit-test-placeholder")
    invalid_response = json.dumps(
        {"source_pmid": "12345678", "evidence_items": "not-a-list", "cases": []}
    )
    valid_response = json.dumps({"source_pmid": "12345678", "evidence_items": [], "cases": []})
    responses = [invalid_response, valid_response]
    calls: list[dict[str, object]] = []

    class FakeOpenAI:
        def __init__(self, **kwargs: object) -> None:
            assert kwargs["base_url"] == "https://gateway.example/v1"
            assert kwargs["max_retries"] == 0
            self.chat = SimpleNamespace(completions=SimpleNamespace(create=self.create))

        def create(self, **kwargs: object) -> object:
            calls.append(kwargs)
            content = responses.pop(0)
            return SimpleNamespace(
                model="audit-model",
                choices=[
                    SimpleNamespace(
                        message=SimpleNamespace(content=content),
                        finish_reason="stop",
                    )
                ],
                usage=SimpleNamespace(
                    prompt_tokens=321,
                    completion_tokens=47,
                    completion_tokens_details=SimpleNamespace(reasoning_tokens=0),
                ),
            )

    monkeypatch.setitem(sys.modules, "openai", SimpleNamespace(OpenAI=FakeOpenAI))
    route = GatewayRouteSpec.from_env()
    receipts = []
    bundle, final_receipt = extract_from_text_with_llm(
        call_key="call-1",
        source_pmid="12345678",
        allele_key="NM_000552.5:c.3797C>A",
        passage_text="Patient carried c.3797C>A.",
        source_locator="PMC1234567 | Table 1 | row#1",
        route=route,
        execute=True,
        receipt_sink=receipts,
    )

    repair_user_payload = json.loads(calls[1]["messages"][1]["content"])
    assert bundle is not None
    assert final_receipt.status == "COMPLETE"
    assert [receipt.call_key for receipt in receipts] == ["call-1", "call-1:repair1"]
    assert [receipt.status for receipt in receipts] == ["SCHEMA_REJECTED", "COMPLETE"]
    assert repair_user_payload["validation_error"]
    assert "evidence_items" in repair_user_payload["validation_error"]
    assert repair_user_payload["validation_error"] == receipts[0].error_message
    assert len(calls) == 2
    assert all(call["max_tokens"] == 8192 for call in calls)
    assert all(
        call["extra_body"] == {"thinking": {"type": "disabled"}}
        for call in calls
    )
    assert final_receipt.prompt_tokens == 321
    assert final_receipt.completion_tokens == 47
    assert final_receipt.reasoning_tokens == 0
    assert "dashscope" not in str(calls).lower()

    responses.extend([invalid_response, invalid_response])
    calls.clear()
    rejected_receipts = []
    rejected_bundle, rejected_final_receipt = extract_from_text_with_llm(
        call_key="call-2",
        source_pmid="12345678",
        allele_key="NM_000552.5:c.3797C>A",
        passage_text="Patient carried c.3797C>A.",
        source_locator="PMC1234567 | Table 1 | row#1",
        route=route,
        execute=True,
        receipt_sink=rejected_receipts,
    )
    assert rejected_bundle is None
    assert rejected_final_receipt.status == "SCHEMA_REJECTED"
    assert [receipt.call_key for receipt in rejected_receipts] == ["call-2", "call-2:repair1"]
    assert [receipt.status for receipt in rejected_receipts] == ["SCHEMA_REJECTED", "SCHEMA_REJECTED"]
    assert len(calls) == 2


def test_pp4_normalization_and_vwd_2b_specificity_gate() -> None:
    allele_key = "GRCh38:chr12:6019621:G>T"
    locator = "PMC10165513 | Table 7 | row#3"
    passage = "c.3797C>A | 42 | 13 | 36 | 18 | 69 | O+ve"
    pp4_rows = [
        _evidence(
            evidence_id="PP4-row3",
            allele_key=allele_key,
            code="PP4",
            quote="c.3797C>A | 42 | 13 | 36",
            source_locator=locator,
        ).model_copy(update={"dedup_entity_key": f"{allele_key}_PP4"}),
        _evidence(
            evidence_id="PP4-row3-alt-format",
            allele_key=allele_key,
            code="PP4",
            quote="18 | 69 | O+ve",
            source_locator=locator,
        ).model_copy(update={"dedup_entity_key": f"{allele_key}|PP4|37168293"}),
    ]
    case_without_specificity = CaseFamilyRecord(
        case_uid="PMID12345678_F3_IC",
        cohort_id="PMID12345678",
        allele_keys=[allele_key],
        labs=[LabMeasurement(assay_name="VWF:Ag", value=36, unit="IU/dL")],
        source_pmid="12345678",
        source_locator=locator,
    )
    bundle = ExtractionBundle(
        source_pmid="12345678",
        evidence_items=pp4_rows,
        cases=[case_without_specificity],
    )

    normalized, scoring_items, held_items = prepare_bundle_for_06a(
        bundle,
        pmcid="PMC10165513",
        disease_subtype="VWD_2B",
        passage_text=passage,
    )

    assert {item.dedup_entity_key for item in normalized.evidence_items} == {f"{allele_key}|PP4"}
    assert not scoring_items
    assert len(held_items) == 2
    assert all(item.adopted is False for item in held_items)
    assert all(
        item.exclusion_reason == "PP4_REQUIRES_VWD_2B_SPECIFIC_PHENOTYPE_EVIDENCE"
        for item in held_items
    )
    assert normalized.cases[0].case_uid == "PMC10165513_F3_IC"
    assert normalized.cases[0].cohort_id == "PMC10165513"

    case_with_multimers = case_without_specificity.model_copy(
        update={
            "multimer_results": [
                MultimerResult(
                    assay_method="SDS-agarose",
                    status="OBSERVED",
                    hmwm_status="REDUCED_OR_ABSENT",
                    raw_text="Reduced high molecular weight multimers",
                )
            ]
        }
    )
    multimer_bundle = bundle.model_copy(update={"cases": [case_with_multimers]})
    _, scoreable_with_multimers, held_with_multimers = prepare_bundle_for_06a(
        multimer_bundle,
        pmcid="PMC10165513",
        disease_subtype="VWD_2B",
        passage_text=f"{passage} VWF multimer analysis showed reduced high molecular weight multimers.",
    )
    allele = normalize_allele(
        raw_hgvs_c="c.3797C>A",
        raw_hgvs_p="p.Pro1266Gln",
        grch38_chrom="12",
        grch38_pos=6019621,
        grch38_ref="G",
        grch38_alt="T",
        exon=28,
    )
    card = evaluate_06a(
        allele=allele,
        disease_subtype="VWD_2B",
        inheritance_mode="AD",
        evidence_items=scoreable_with_multimers,
    )
    adopted_pp4 = [item for item in card.adopted_evidence if item.code == "PP4"]
    duplicate_pp4 = [
        item for item in card.excluded_evidence if item.code == "PP4" and "DUPLICATE" in (item.exclusion_reason or "")
    ]
    assert held_with_multimers == []
    assert len(adopted_pp4) == 1
    assert len(duplicate_pp4) == 1
    assert card.tavtigian_points == 1

    held_card = evaluate_06a(
        allele=allele,
        disease_subtype="VWD_2B",
        inheritance_mode="AD",
        evidence_items=[],
    )
    _apply_held_pp4_review(held_card, held_items)
    assert held_card.status == "NEEDS_HUMAN_REVIEW"
    assert held_card.human_review_required is True
    assert len([item for item in held_card.excluded_evidence if item.code == "PP4"]) == 2
    assert any("PP4 held" in reason for reason in held_card.human_review_reasons)


def test_live5_v3_pp1_ps4_replay_rejects_single_case_claims() -> None:
    allele_key = "GRCh38:chr12:6019621:G>T"
    discussion_locator = "PMC10165513 | sec:DISCUSSION | p#12"
    table_locator = "PMC10165513 | Table 7 | row#3"
    discussion_quote = (
        "However, the heterozygous variant (c.3797C>A) (rs61749370) was identified "
        "as a likely pathogenic variant in one IC in family 3 in this study."
    )
    table_quote = "c.3797C>A | 42 | 13 | 36 | 18 | 69 | O+ve"
    ps4 = _evidence(
        evidence_id="37168293-PS4-1",
        allele_key=allele_key,
        code="PS4",
        quote=discussion_quote,
        category="CASE_SEGREGATION",
        source_locator=discussion_locator,
    )
    pp1 = _evidence(
        evidence_id="37168293-E1",
        allele_key=allele_key,
        code="PP1",
        quote=table_quote,
        category="CASE_SEGREGATION",
        source_locator=table_locator,
    )
    discussion_case = CaseFamilyRecord(
        case_uid="PMC10165513_37168293-F3-IC",
        cohort_id="PMC10165513",
        family_id="3",
        allele_keys=[allele_key],
        source_pmid="37168293",
        source_locator=discussion_locator,
    )
    table_case = CaseFamilyRecord(
        case_uid="PMC10165513_37168293-T7-R3",
        cohort_id="PMC10165513",
        allele_keys=[allele_key],
        source_pmid="37168293",
        source_locator=table_locator,
    )

    discussion_bundle = ExtractionBundle(
        source_pmid="37168293",
        evidence_items=[ps4],
        cases=[discussion_case],
    )
    table_bundle = ExtractionBundle(
        source_pmid="37168293",
        evidence_items=[pp1],
        cases=[table_case],
    )
    _, discussion_scoreable, held_ps4 = prepare_bundle_for_06a(
        discussion_bundle,
        pmcid="PMC10165513",
        disease_subtype="VWD_2B",
        passage_text=discussion_quote,
    )
    _, table_scoreable, held_pp1 = prepare_bundle_for_06a(
        table_bundle,
        pmcid="PMC10165513",
        disease_subtype="VWD_2B",
        passage_text=table_quote,
    )

    assert discussion_scoreable == []
    assert table_scoreable == []
    assert [(item.evidence_id, item.exclusion_reason) for item in held_ps4] == [
        (
            "37168293-PS4-1",
            "PS4_REQUIRES_MULTIPLE_INDEPENDENT_PROBANDS_OR_CASE_CONTROL_SUPPORT",
        )
    ]
    assert [(item.evidence_id, item.exclusion_reason) for item in held_pp1] == [
        (
            "37168293-E1",
            "PP1_REQUIRES_FAMILY_LEVEL_COSEGREGATION_OF_MULTIPLE_AFFECTED_MEMBERS",
        )
    ]
    assert all(item.adopted is False for item in [*held_ps4, *held_pp1])

    allele = normalize_allele(
        raw_hgvs_c="c.3797C>A",
        raw_hgvs_p="p.Pro1266Gln",
        grch38_chrom="12",
        grch38_pos=6019621,
        grch38_ref="G",
        grch38_alt="T",
        exon=28,
    )
    card = evaluate_06a(
        allele=allele,
        disease_subtype="VWD_2B",
        inheritance_mode="AD",
        evidence_items=[*discussion_scoreable, *table_scoreable],
    )
    _apply_held_evidence_review(card, [*held_ps4, *held_pp1])
    assert card.candidate_class == "VUS"
    assert not any(item.code == "PP4" for item in card.adopted_evidence)
    assert card.human_review_required is True
    assert card.status == "NEEDS_HUMAN_REVIEW"


def test_pp1_and_ps4_gates_accept_explicit_family_and_independent_case_support() -> None:
    allele_key = "NM_000552.5:c.3797C>A"
    family_locator = "PMC9999999 | Fig. 2 | family A"
    family_quote = (
        "The variant co-segregated with disease in 3 affected family members, "
        "including the proband, sister, and mother."
    )
    family_case = CaseFamilyRecord(
        case_uid="PMC9999999_FAMILY_A",
        cohort_id="PMC9999999",
        family_id="A",
        granularity="FAMILY_LEVEL",
        allele_keys=[allele_key],
        source_pmid="99999999",
        source_locator=family_locator,
    )
    pp1_bundle = ExtractionBundle(
        source_pmid="99999999",
        evidence_items=[
            _evidence(
                evidence_id="pp1-adequate",
                allele_key=allele_key,
                code="PP1",
                quote=family_quote,
                category="CASE_SEGREGATION",
                source_locator=family_locator,
            )
        ],
        cases=[family_case],
    )
    _, pp1_scoreable, pp1_held = prepare_bundle_for_06a(
        pp1_bundle,
        pmcid="PMC9999999",
        disease_subtype="VWD_2B",
        passage_text=family_quote,
    )

    ps4_quote = (
        "Three unrelated probands carrying the variant were found in this study, "
        "which compared cases with 20 controls."
    )
    ps4_bundle = ExtractionBundle(
        source_pmid="99999999",
        evidence_items=[
            _evidence(
                evidence_id="ps4-adequate",
                allele_key=allele_key,
                code="PS4",
                quote=ps4_quote,
                category="CASE_SEGREGATION",
                source_locator="PMC9999999 | Table 1 | cohort counts",
            )
        ],
        cases=[],
    )
    _, ps4_scoreable, ps4_held = prepare_bundle_for_06a(
        ps4_bundle,
        pmcid="PMC9999999",
        disease_subtype="VWD_2B",
        passage_text=ps4_quote,
    )

    assert [item.code for item in pp1_scoreable] == ["PP1"]
    assert pp1_held == []
    assert [item.code for item in ps4_scoreable] == ["PS4"]
    assert ps4_held == []


def test_epmc_fulltext_retries_temporary_errors_and_shares_success_cache(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    attempts: list[int] = []
    sleeps: list[float] = []
    responses: list[object] = [
        urllib.error.HTTPError("https://example.test", 503, "unavailable", None, None),
        TimeoutError("read timed out"),
    ]

    class FakeResponse:
        def __init__(self) -> None:
            self.reads = iter([b"<article />", b""])

        def __enter__(self) -> "FakeResponse":
            return self

        def __exit__(self, *_: object) -> None:
            return None

        def read(self, _: int) -> bytes:
            return next(self.reads)

    def fake_urlopen(*_: object, **__: object) -> object:
        attempts.append(len(attempts) + 1)
        if responses:
            response = responses.pop(0)
            if isinstance(response, Exception):
                raise response
            return response
        return FakeResponse()

    monkeypatch.setattr("vwf_agent.adapters.fulltext_slicer.urllib.request.urlopen", fake_urlopen)
    monkeypatch.setattr("vwf_agent.adapters.fulltext_slicer.time.sleep", sleeps.append)
    monkeypatch.setattr("vwf_agent.adapters.fulltext_slicer.random.uniform", lambda _a, _b: 1.0)

    shared_path = tmp_path / "shared" / "source-cache.sqlite3"
    first_store = CheckpointStore(tmp_path / "first" / "state.sqlite3", shared_cache_path=shared_path)
    xml_text, status, error = fetch_epmc_fulltext_xml(
        "PMC1234567",
        store=first_store,
        online=True,
        base_backoff_seconds=0.25,
    )

    assert xml_text == "<article />"
    assert status == "FETCHED_XML"
    assert error is None
    assert len(attempts) == 3
    assert sleeps == [0.25, 0.5]

    second_store = CheckpointStore(tmp_path / "second" / "state.sqlite3", shared_cache_path=shared_path)
    assert second_store.cache_get("epmc_fulltext_xml:PMC1234567") == {
        "xml": "<article />",
        "fetch_attempts": 3,
    }
    assert second_store.shared_cache_hits == 1
    assert second_store.cache_get("epmc_fulltext_xml:PMC_FAILED") is None


def test_epmc_fulltext_does_not_retry_permanent_http_errors(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls: list[int] = []
    sleeps: list[float] = []

    def not_found(*_: object, **__: object) -> None:
        calls.append(1)
        raise urllib.error.HTTPError("https://example.test", 404, "not found", None, None)

    monkeypatch.setattr("vwf_agent.adapters.fulltext_slicer.urllib.request.urlopen", not_found)
    monkeypatch.setattr("vwf_agent.adapters.fulltext_slicer.time.sleep", sleeps.append)

    xml_text, status, error = fetch_epmc_fulltext_xml("PMC1234567", online=True)

    assert xml_text is None
    assert status == "NOT_OPEN_ACCESS_404"
    assert "attempts=1" in (error or "")
    assert len(calls) == 1
    assert sleeps == []


@pytest.mark.parametrize(
    ("vcv", "variation_id", "variant_attrs", "expected_pos", "expected_ref", "expected_alt"),
    [
        (
            "VCV003336257",
            "3336257",
            'positionVCF="6018860" referenceAlleleVCF="ACTC" alternateAlleleVCF="A"',
            6018860,
            "ACTC",
            "A",
        ),
        (
            "VCV003393381",
            "3393381",
            'positionVCF="6018737" referenceAlleleVCF="T" alternateAlleleVCF="TGTC"',
            6018737,
            "T",
            "TGTC",
        ),
    ],
)
def test_clinvar_vcv_grch38_coordinates_fill_non_snp_gnomad_ids(
    vcv: str,
    variation_id: str,
    variant_attrs: str,
    expected_pos: int,
    expected_ref: str,
    expected_alt: str,
) -> None:
    xml_text = f"""<VariationArchive Accession=\"{vcv}\" VariationID=\"{variation_id}\">
      <Classifications><GermlineClassification><Description>Uncertain significance</Description></GermlineClassification></Classifications>
      <SimpleAllele VariationID=\"{variation_id}\">
        <SequenceLocation Assembly=\"GRCh38\" Chr=\"12\" start=\"5948877\" stop=\"6124670\" />
        <SequenceLocation Assembly=\"GRCh38\" forDisplay=\"true\" Chr=\"12\" {variant_attrs} />
      </SimpleAllele>
    </VariationArchive>"""
    record = ClinVarAdapter.parse_vcv_xml(xml_text)
    allele = normalize_allele(
        raw_hgvs_c="c.3835G>A",
        grch38_chrom=None,
        grch38_pos=None,
        grch38_ref=None,
        grch38_alt=None,
        exon=28,
    )

    enriched, source = _allele_with_clinvar_coordinates(allele, record)

    assert source == "CLINVAR_VCV_XML"
    assert enriched.grch38_chrom == "12"
    assert enriched.grch38_pos == expected_pos
    assert enriched.grch38_ref == expected_ref
    assert enriched.grch38_alt == expected_alt
    assert GnomadClient.allele_to_variant_id(enriched) == (
        f"12-{expected_pos}-{expected_ref}-{expected_alt}"
    )


def test_clinvar_vcv_missing_sequence_location_does_not_guess_coordinates() -> None:
    record = ClinVarAdapter.parse_vcv_xml(
        '<VariationArchive Accession="VCV000000001" VariationID="1">'
        '<Classifications><GermlineClassification><Description>Uncertain significance</Description>'
        '</GermlineClassification></Classifications></VariationArchive>'
    )
    allele = normalize_allele(
        raw_hgvs_c="c.3835G>A",
        grch38_chrom=None,
        grch38_pos=None,
        grch38_ref=None,
        grch38_alt=None,
        exon=28,
    )

    enriched, source = _allele_with_clinvar_coordinates(allele, record)

    assert source is None
    assert enriched.grch38_pos is None
    assert enriched.grch38_ref is None
    assert enriched.grch38_alt is None


def test_shared_cache_imports_only_successful_source_cache_rows(tmp_path: Path) -> None:
    prior = CheckpointStore(tmp_path / "prior" / "state.sqlite3")
    prior.cache_put(
        "epmc_fulltext_xml:PMC1234567",
        "epmc_fulltext_xml",
        {"xml": "<article />"},
    )
    prior.cache_put(
        "e2e_extraction:call-1",
        "e2e_verified_extraction",
        {"bundle": {"evidence_items": []}},
    )
    shared_path = tmp_path / "shared" / "sources.sqlite3"
    importing_store = CheckpointStore(
        tmp_path / "importer" / "state.sqlite3",
        shared_cache_path=shared_path,
    )

    imported = importing_store.import_successful_caches(prior.db_path)
    consumer = CheckpointStore(tmp_path / "consumer" / "state.sqlite3", shared_cache_path=shared_path)

    assert imported == 1
    assert consumer.cache_get("epmc_fulltext_xml:PMC1234567") == {"xml": "<article />"}
    assert consumer.shared_cache_hits == 1
    assert consumer.cache_get("e2e_extraction:call-1") is None


def test_fulltext_failed_pmcid_is_negative_cached_for_one_run(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    calls: list[str] = []

    def unavailable(pmcid: str, **_: object) -> tuple[None, str, str]:
        calls.append(pmcid)
        return None, "HTTP_UNAVAILABLE", "upstream timeout"

    monkeypatch.setattr("vwf_agent.orchestrator.fetch_epmc_fulltext_xml", unavailable)
    failure_cache: dict[str, tuple[str, str | None]] = {}
    store = CheckpointStore(tmp_path / "negative-cache.sqlite3")

    first = _fetch_fulltext_with_run_negative_cache(
        "PMC4544753",
        store=store,
        online=True,
        failure_cache=failure_cache,
    )
    second = _fetch_fulltext_with_run_negative_cache(
        "PMC4544753",
        store=store,
        online=True,
        failure_cache=failure_cache,
    )

    assert calls == ["PMC4544753"]
    assert first == (None, "HTTP_UNAVAILABLE", "upstream timeout", False)
    assert second[0] is None and second[1] == "HTTP_UNAVAILABLE" and second[3] is True
    assert "negative cache reused" in (second[2] or "").lower()


def test_live_llm_without_matched_fulltext_uses_skipped_status(
    tmp_path: Path,
) -> None:
    config = EndToEndConfig(
        excel=PROJECT_ROOT / "data/raw/Clinvar_HGMD_merge_20260312.xlsx",
        output_dir=tmp_path / "no-matched-text",
        run_id="no-matched-text",
        exon=28,
        hgmd_dm_only=True,
        limit=5,
        online=False,
        execute_llm=True,
        env_file=tmp_path / "empty.env",
        shared_cache_db=None,
    )
    config.env_file.write_text("", encoding="utf-8")

    run_end_to_end_pilot(config)

    summary = json.loads((config.output_dir / "e2e_audit_summary.json").read_text())
    assert summary["receipt_status_counts"]["SKIPPED_NO_INPUT"] == 5
    assert all(
        variant["llm_receipt_statuses"] == ["SKIPPED_NO_INPUT"]
        for variant in summary["variants"]
    )
    receipts = json.loads((config.output_dir / "receipts.json").read_text())
    llm_receipts = [receipt for receipt in receipts if receipt["stage"] == "EXTRACT_STRUCTURED_EVIDENCE"]
    assert len(llm_receipts) == 5
    assert all(receipt["status"] == "SKIPPED_NO_INPUT" for receipt in llm_receipts)


def test_e2e_quota_block_short_circuits_later_llm_slices(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    input_file = tmp_path / "cohort.xlsx"
    input_file.write_bytes(b"fixture")
    env_file = tmp_path / "empty.env"
    env_file.write_text("", encoding="utf-8")
    monkeypatch.setenv("VWF_LLM_BASE_URL", "https://gateway.example/v1")
    monkeypatch.setenv("VWF_LLM_MODEL", "deepseek-v4.1-flash")
    monkeypatch.setenv("VWF_LLM_API_KEY_ENV", "TEST_LLM_KEY")
    monkeypatch.setenv("TEST_LLM_KEY", "unit-test-placeholder")

    allele = normalize_allele(
        raw_hgvs_c="c.3797C>A",
        raw_hgvs_p="p.Pro1266Gln",
        grch38_chrom="12",
        grch38_pos=6019621,
        grch38_ref="G",
        grch38_alt="T",
        exon=28,
    ).model_copy(update={"hgmd_disease": "VWD 2B"})
    monkeypatch.setattr(
        "vwf_agent.orchestrator.load_clinvar_hgmd_merge",
        lambda _: [allele],
    )
    monkeypatch.setattr(
        "vwf_agent.orchestrator.select_pilot_vus_cohort",
        lambda *args, **kwargs: [allele],
    )

    pmcids = ["PMC9000001", "PMC9000002", "PMC9000003", "PMC9000004"]

    class FakeLiteratureRetriever:
        def __init__(self, *, store: CheckpointStore) -> None:
            self.store = store

        def retrieve(self, *args: object, **kwargs: object) -> object:
            records = [
                SimpleNamespace(
                    pmid=str(10000001 + index),
                    pmcid=pmcid,
                    fulltext_xml_available=True,
                )
                for index, pmcid in enumerate(pmcids)
            ]
            return SimpleNamespace(
                ok=True,
                warnings=[],
                mode="online_live",
                records=records,
            )

    monkeypatch.setattr("vwf_agent.orchestrator.LiteratureRetriever", FakeLiteratureRetriever)
    xml_text = (
        "<article><body><sec><title>Results</title>"
        "<p>One patient carried c.3797C&gt;A in VWF.</p>"
        "</sec></body></article>"
    )
    monkeypatch.setattr(
        "vwf_agent.orchestrator.fetch_epmc_fulltext_xml",
        lambda pmcid, **kwargs: (xml_text, "FETCHED_XML", None),
    )

    class PermissionDeniedError(Exception):
        status_code = 403
        code = "insufficient_user_quota"
        body = {
            "error": {
                "code": "insufficient_user_quota",
                "message": "insufficient_user_quota",
            }
        }

        def __str__(self) -> str:
            return "403 insufficient_user_quota"

    network_calls: list[dict[str, object]] = []

    class FakeOpenAI:
        def __init__(self, **kwargs: object) -> None:
            self.chat = SimpleNamespace(
                completions=SimpleNamespace(create=self.create),
            )

        def create(self, **kwargs: object) -> object:
            network_calls.append(kwargs)
            raise PermissionDeniedError()

    monkeypatch.setitem(sys.modules, "openai", SimpleNamespace(OpenAI=FakeOpenAI))

    config = EndToEndConfig(
        excel=input_file,
        output_dir=tmp_path / "quota-short-circuit",
        run_id="quota-short-circuit",
        exon=28,
        hgmd_dm_only=True,
        limit=5,
        online=False,
        execute_llm=True,
        env_file=env_file,
        cohorts_dir=None,
        shared_cache_db=None,
    )
    run_end_to_end_pilot(config)

    summary = json.loads((config.output_dir / "e2e_audit_summary.json").read_text())
    receipts = json.loads((config.output_dir / "receipts.json").read_text())
    llm_receipts = [
        receipt for receipt in receipts
        if receipt["stage"] == "EXTRACT_STRUCTURED_EVIDENCE"
        and not receipt["call_key"].endswith("no-matched-passage")
    ]

    assert len(network_calls) == 1
    assert summary["receipt_status_counts"]["QUOTA_BLOCKED"] == 4
    assert summary["llm_batch_quota_blocked"] is True
    assert summary["llm_batch_short_circuited_count"] == 3
    assert len(llm_receipts) == 4
    assert all(receipt["status"] == "QUOTA_BLOCKED" for receipt in llm_receipts)
    assert llm_receipts[0]["error_code"] == "insufficient_user_quota"
    assert all(
        receipt["error_code"] == "BATCH_SHORT_CIRCUITED_AFTER_QUOTA_BLOCK"
        and "batch short-circuited" in receipt["error_message"].lower()
        for receipt in llm_receipts[1:]
    )
    assert summary["variants"][0]["llm_extraction_input_locators"] == [
        "PMC9000001 | sec:Results | p#1"
    ]


def test_conflicting_allele_passages_never_reach_llm_extractor() -> None:
    xml_cache = PROJECT_ROOT / "outputs/pilot_exon28_fulltext/lit_cache.sqlite3"
    cache = CheckpointStore(xml_cache)
    cached = cache.cache_get("epmc_fulltext_xml:PMC10165513")
    assert cached is not None and isinstance(cached.get("xml"), str)

    allele = normalize_allele(
        raw_hgvs_c="c.3797C>A",
        raw_hgvs_p="p.Pro1266Gln",
        rsid="rs61749370",
        exon=28,
    )
    sliced = slice_fulltext_xml_for_allele(
        cached["xml"],
        allele=allele,
        pmid="37168293",
        pmcid="PMC10165513",
    )
    llm_passages = [hit.verbatim_text for hit in _matched_fulltext_hits(sliced)]

    assert any("c.3797C>T" in hit.verbatim_text for hit in sliced.conflicting_allele_hits)
    assert llm_passages
    assert all("c.3797C>T" not in passage for passage in llm_passages)
    assert all(hit.allele_match_verdict == "ALLELE_MATCHED" for hit in _matched_fulltext_hits(sliced))


def test_predictor_adapter_vcep_thresholds_and_rc13_dedup(tmp_path: Path) -> None:
    allele = normalize_allele(
        raw_hgvs_c="c.3797C>A",
        raw_hgvs_p="p.Pro1266Gln",
        grch38_chrom="12",
        grch38_pos=6000000,
        grch38_ref="G",
        grch38_alt="T",
        exon=28,
    )
    high_revel = PredictorScores(
        chrom="12",
        pos=6000000,
        ref="G",
        alt="T",
        revel=0.70,
        source_locator="predictors.tsv:row#2",
    )
    low_scores = PredictorScores(
        chrom="12",
        pos=6000000,
        ref="G",
        alt="T",
        revel=0.20,
        spliceai_max=0.05,
        source_locator="predictors.tsv:row#3",
    )
    correlated_scores = PredictorScores(
        chrom="12",
        pos=6000000,
        ref="G",
        alt="T",
        revel=0.70,
        alphamissense=0.90,
        source_locator="predictors.tsv:row#4",
    )

    pp3_items = build_predictor_evidence_items(
        allele, high_revel, rule_set_id="CLINGEN_VWD_GN081_V1_0"
    )
    bp4_items = build_predictor_evidence_items(
        allele, low_scores, rule_set_id="CLINGEN_VWD_GN081_V1_0"
    )
    correlated_items = build_predictor_evidence_items(
        allele, correlated_scores, rule_set_id="CLINGEN_VWD_GN081_V1_0"
    )

    assert [item.code for item in pp3_items] == ["PP3_Supporting"]
    assert [item.code for item in bp4_items] == ["BP4_Supporting"]
    assert len(correlated_items) == 2
    assert {item.predictor_family for item in correlated_items} == {"MISSENSE_CONSERVATION"}
    card = evaluate_06a(
        allele=allele,
        disease_subtype="VWD_2M",
        inheritance_mode="AD",
        evidence_items=correlated_items,
    )
    assert len(card.adopted_evidence) == 1
    assert len(card.excluded_evidence) == 1
    assert card.excluded_evidence[0].exclusion_reason.startswith(
        "CORRELATED_PREDICTOR_ALREADY_COUNTED:"
    )

    slice_path = tmp_path / "predictors.tsv"
    slice_path.write_text(
        "chrom\tpos\tref\talt\trevel\tspliceai_max\talphamissense\tcadd_phred\n"
        "chr12\t6000000\tG\tT\t0.70\t0.05\t0.90\t25.0\n",
        encoding="utf-8",
    )
    assert PredictorSliceAdapter(slice_path).lookup(allele).revel == 0.70


def test_e2e_orchestrator_dry_run_reproducible_and_zero_false_upgrades(tmp_path: Path) -> None:
    config = EndToEndConfig(
        excel=PROJECT_ROOT / "data/raw/Clinvar_HGMD_merge_20260312.xlsx",
        output_dir=tmp_path / "pilot",
        run_id="audit-five-variants",
        exon=28,
        hgmd_dm_only=True,
        limit=5,
        max_pmcids_per_variant=5,
        cohorts_dir=PROJECT_ROOT / "data/cohorts",
        env_file=tmp_path / "unused.env",
        online=False,
        execute_llm=False,
        shared_cache_db=None,
    )

    first = run_end_to_end_pilot(config)
    first_summary = json.loads((config.output_dir / "e2e_audit_summary.json").read_text())
    second = run_end_to_end_pilot(config)
    second_summary = json.loads((config.output_dir / "e2e_audit_summary.json").read_text())

    expected_files = {
        "variant_evidence_cards.json",
        "case_family_evidence_table.json",
        "review_conflict_log.json",
        "pilot_summary_report.json",
        "manifest.json",
        "receipts.json",
        "e2e_audit_summary.json",
    }
    assert expected_files <= {path.name for path in config.output_dir.iterdir()}
    assert first.manifest.n_alleles == second.manifest.n_alleles == 5
    assert first_summary == second_summary
    assert first_summary["selected_allele_count"] == 5
    assert first_summary["predictor_slice_status"] == "NOT_CONFIGURED"
    assert json.loads((config.output_dir / "manifest.json").read_text())["predictor_slice_status"] == "NOT_CONFIGURED"
    assert json.loads((config.output_dir / "pilot_summary_report.json").read_text())["predictor_slice_status"] == "NOT_CONFIGURED"
    assert first_summary["candidate_upgrade_count"] == 0
    assert sum(card.candidate_class in {"P", "LP"} for card in second.cards_06a) == 0
    assert all(
        variant["llm_receipt_statuses"] == ["DRY_RUN"]
        for variant in second_summary["variants"]
    )
    receipts = json.loads((config.output_dir / "receipts.json").read_text())
    assert receipts
    assert all(receipt["status"] == "DRY_RUN" for receipt in receipts)
