"""Regressions for Phase 3.3 literature admission and targeted retries."""

from __future__ import annotations

import json
import runpy
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from vwf_agent.adapters.fulltext_slicer import FullTextHit, slice_fulltext_xml_for_allele
from vwf_agent.llm_extractor import (
    PM3_PHASE_UNCONFIRMED,
    PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED,
    QUOTE_ALLELE_MISMATCH,
    ExtractionBundle,
    extract_from_text_with_llm,
    prepare_bundle_for_06a,
    verify_extraction_bundle,
)
from vwf_agent.normalize import normalize_allele
from vwf_agent.orchestrator import (
    EndToEndConfig,
    _append_audit_review_entries,
    _apply_held_evidence_review,
    _prepare_extraction_hit,
    run_end_to_end_pilot,
)
from vwf_agent.rules_06a import evaluate_06a
from vwf_agent.schemas import EvidenceItem, GatewayRouteSpec
from vwf_agent.store import CheckpointStore

TARGET = normalize_allele(
    raw_hgvs_c="c.3835G>A", raw_hgvs_p="p.Val1279Ile", rsid="rs61749376",
    grch38_pos=6019583, grch38_ref="C", grch38_alt="T", exon=28,
)
TARGET_4238 = normalize_allele(
    raw_hgvs_c="c.4238C>T", raw_hgvs_p="p.Pro1413Leu",
    grch38_pos=6019180, grch38_ref="G", grch38_alt="A", exon=28,
)
LOCATOR = "PMC9086814 | sec:Discussion | p#22"
VALID_QUOTE = "The c.3835G>A variant was observed in the proband."
OTHER_PHASE_QUOTE = (
    "This patient was identified as a compound heterozygote for missense variants within exons 17 and 20. "
    "The co-presence of two variants (c.2278C>T and c.2561G>A) that reduce the binding capacity of VWF "
    "to FVIII implied the diagnosis of type-2N VWD ( 4 )."
)


def _evidence(hit: FullTextHit, evidence_id: str, code: str, quote: str | None, **updates) -> EvidenceItem:
    return EvidenceItem(
        evidence_id=evidence_id,
        allele_key=hit.allele_key,
        category="CASE_SEGREGATION",  # Reproduces the original PM3 category that bypassed the 06A guard.
        code=code,
        direction="PATHOGENIC",
        strength="SUPPORTING",
        dedup_entity_key=evidence_id,
        source_type="ORIGINAL_PAPER",
        source_pmid=hit.pmid,
        source_locator=hit.locator,
        verbatim_quote=quote,
    ).model_copy(update=updates)


def _paragraph(text: str, *, pmid: str = "35505650", allele=TARGET, locator: str = LOCATOR) -> FullTextHit:
    return FullTextHit(
        pmid=pmid,
        pmcid=locator.split(" | ")[0],
        allele_key=allele.allele_key,
        section_type="PARAGRAPH",
        locator=locator,
        matched_tokens=[allele.canonical_hgvs_c],
        allele_match_verdict="ALLELE_MATCHED",
        verbatim_text=text,
    )


@pytest.mark.parametrize(
    ("allele", "pmid", "locator", "evidence_id", "code", "quote", "context"),
    [
        (TARGET, "35505650", LOCATOR, "35505650-E1", "PM3", OTHER_PHASE_QUOTE, ""),
        (
            TARGET, "37168293", "PMC10165513 | sec:DISCUSSION | p#13", "37168293-PS3-1", "PS3",
            "The multimeric analysis was normal, and it caused enhanced platelet aggregation.",
            "Another variant, (c.3797C>T) (rs61749370), was identified in one AFM in family 9. ",
        ),
        (
            TARGET, "37168293", "PMC10165513 | sec:DISCUSSION | p#13", "37168293-PP4-1", "PP4",
            "This variant results in a change in amino acid from Proline to Leucine [ 15 ] "
            "and is associated with atypical type 2B VWD.",
            "Another variant, (c.3797C>T) (rs61749370), was identified in one AFM in family 9. ",
        ),
        (
            TARGET, "37168293", "PMC10165513 | sec:DISCUSSION | p#13", "37168293-PS4-1", "PS4",
            "Another variant, (c.3797C>T) (rs61749370), was identified in one AFM in family 9 in heterozygous form.",
            "",
        ),
        (
            TARGET_4238, "33134807", "PMC7591350 | sec:body | p#4", "33134807-PS4-1", "PS4",
            "To understand better the effect of this new p.(Val510 = ) variant which appears to be relatively "
            "frequent in Martinique, we investigated 21 additional Martinican patients exhibiting the same variant.",
            "",
        ),
    ],
    ids=["35505650-E1", "37168293-PS3-1", "37168293-PP4-1", "37168293-PS4-1", "33134807-PS4-1"],
)
def test_live50_wrong_allele_quotes_are_excluded_and_logged(
    tmp_path, allele, pmid, locator, evidence_id, code, quote, context,
) -> None:
    hit = _paragraph(f"{context}{quote} Separately, {allele.canonical_hgvs_c} was observed.", pmid=pmid,
                     allele=allele, locator=locator)
    item = _evidence(hit, evidence_id, code, quote, phase_status="UNCONFIRMED", adopted=True)
    bundle = ExtractionBundle(source_pmid=pmid, evidence_items=[item], cases=[])
    scoreable, held, _, warnings = _prepare_extraction_hit(bundle, allele=allele, scope="VWD_1", hit=hit)
    assert scoreable == []
    assert warnings == []
    assert [(e.evidence_id, e.exclusion_reason, e.adopted) for e in held] == [
        (evidence_id, QUOTE_ALLELE_MISMATCH, False)
    ]
    assert held[0].depends_on_unconfirmed_phase is (code == "PM3")

    card = evaluate_06a(allele=allele, disease_subtype="VWD_1", inheritance_mode="AD", evidence_items=scoreable)
    _apply_held_evidence_review(card, held)
    assert card.adopted_evidence == []
    assert card.excluded_evidence == held
    assert card.status == "NEEDS_HUMAN_REVIEW"
    assert card.human_review_required

    path = tmp_path / "review_conflict_log.json"
    _append_audit_review_entries(
        path, receipts=[], quarantined=[], verification_warnings=[], held_evidence=[(allele.allele_key, held[0])],
    )
    entry, = json.loads(path.read_text())
    assert entry["target_id"] == allele.allele_key
    assert entry["missing_evidence"] == [evidence_id, locator, quote]
    assert QUOTE_ALLELE_MISMATCH in entry["conflict_categories"]
    assert (PM3_PHASE_UNCONFIRMED in entry["conflict_categories"]) is (code == "PM3")


@pytest.mark.parametrize("phase", ["UNCONFIRMED", "TRANS"])
def test_pm3_phase_gate_applies_even_to_matching_case_segregation_quote(phase: str) -> None:
    hit = _paragraph(VALID_QUOTE)
    item = _evidence(hit, "target-pm3", "PM3", VALID_QUOTE, phase_status=phase)
    bundle = ExtractionBundle(source_pmid=hit.pmid, evidence_items=[item], cases=[])
    scoreable, held, _, _ = _prepare_extraction_hit(bundle, allele=TARGET, scope="VWD_2N", hit=hit)
    _, direct_scoreable, direct_held = prepare_bundle_for_06a(
        bundle, pmcid=hit.pmcid, disease_subtype="VWD_2N", passage_text=hit.verbatim_text,
    )
    assert (direct_scoreable, direct_held) == (scoreable, held)
    if phase == "UNCONFIRMED":
        assert scoreable == [] and len(held) == 1
        assert held[0].depends_on_unconfirmed_phase is True
        assert held[0].exclusion_reason == PM3_PHASE_UNCONFIRMED
    else:
        assert held == [] and scoreable == [item]


def test_wire_pm3_phase_guard_reaches_the_frozen_evaluator() -> None:
    hit = _paragraph(VALID_QUOTE)
    raw = _evidence(hit, "pm3-wire", "PM3_Supporting", VALID_QUOTE, phase_status="UNCONFIRMED")
    assert not raw.depends_on_unconfirmed_phase  # Simulate an older serialized extraction.
    item = EvidenceItem.model_validate_json(raw.model_dump_json())
    assert item.depends_on_unconfirmed_phase
    card = evaluate_06a(allele=TARGET, disease_subtype="VWD_2N", inheritance_mode="AR", evidence_items=[item])
    assert card.adopted_evidence == []
    assert card.excluded_evidence[0].exclusion_reason == PM3_PHASE_UNCONFIRMED
    assert card.human_review_required


@pytest.mark.parametrize(
    ("quote", "passage", "admitted"),
    [
        ("NM_000552.5:c.3835G > A", "A proband carried NM_000552.5:c.3835G>A.", True),
        ("p.(Val1279Ile)", "A proband carried p.(Val1279Ile).", True),
        ("GRCh38:chr12:6019583:C>T", "A proband carried GRCh38:chr12:6019583:C>T.", True),
        ("c.3835G>A", "A proband carried c.3835G>AT.", False),
        ("c.3835G>A", "A proband carried NM_123456.5:c.3835G>A.", False),
        ("rs61749376", "A proband carried rs61749376.", False),
        ("c.3835G>A was found in a knockout", "c.3835G>A was found in a proband.", False),
        (None, "A proband carried c.3835G>A.", False),
    ],
)
def test_quote_matches_full_variant_tokens_in_the_source(quote, passage, admitted) -> None:
    hit = _paragraph(passage)
    item = _evidence(hit, "exact-quote", "PS3", quote, phase_status="UNCONFIRMED")
    bundle = ExtractionBundle(source_pmid=hit.pmid, evidence_items=[item], cases=[])
    verified, warnings = verify_extraction_bundle(
        bundle, target_allele=TARGET, passage_text=hit.verbatim_text, source_locator=hit.locator,
    )
    assert bool(verified.evidence_items) is admitted
    assert bool(warnings) is not admitted


@pytest.mark.parametrize(
    ("row_allele", "quote", "include_locator", "admitted"),
    [
        ("c.3835G>A", "VWF:Ag 15%", True, False),
        ("c.3835G>A", "VWF:Ag 15%", False, False),
        ("p.Val1279Ile", "c.3835G>A", True, False),  # Target appears only in the header.
        ("c.3835G>A and c.3797C>T", "VWF:Ag 15%", True, False),
        ("c.3835G>A and c.3797C>T", "c.3797C>T", True, False),
    ],
)
def test_table_quote_needs_an_explicit_binding_to_the_verified_target_row(
    row_allele, quote, include_locator, admitted,
) -> None:
    xml = (
        "<article><table-wrap><table>"
        "<tr><th>Example: c.3835G&gt;A</th><th>Assay</th></tr>"
        f"<tr><td>{row_allele.replace('>', '&gt;')}</td><td>VWF:Ag 15%</td></tr>"
        "</table></table-wrap></article>"
    )
    hit, = slice_fulltext_xml_for_allele(xml, allele=TARGET, pmid="35505650", pmcid="PMC9086814").allele_matched_hits
    item = _evidence(hit, "table-evidence", "PS3", quote, source_locator=hit.locator if include_locator else "")
    bundle = ExtractionBundle(source_pmid=hit.pmid, evidence_items=[item], cases=[])
    scoreable, held, _, _ = _prepare_extraction_hit(bundle, allele=TARGET, scope="VWD_1", hit=hit)
    assert bool(scoreable) is admitted
    expected_reason = (
        PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED
        if row_allele == "c.3835G>A" and include_locator and quote == "VWF:Ag 15%"
        else QUOTE_ALLELE_MISMATCH
    )
    assert [e.exclusion_reason for e in held] == [expected_reason]


def test_live_and_resumed_orchestrator_quarantine_the_same_evidence(tmp_path, monkeypatch) -> None:
    source = tmp_path / "cohort.xlsx"
    source.touch()
    config = EndToEndConfig(
        excel=source, output_dir=tmp_path / "out", cohorts_dir=None, shared_cache_db=None,
        execute_llm=True, env_file=tmp_path / "unused.env", online=False,
    )
    monkeypatch.setattr("vwf_agent.orchestrator.load_clinvar_hgmd_merge", lambda _: [TARGET])
    monkeypatch.setattr("vwf_agent.orchestrator.select_pilot_vus_cohort", lambda *_, **__: [TARGET])
    pmcid = "PMC9086814"
    pmid = "35505650"
    record = SimpleNamespace(pmid=pmid, pmcid=pmcid, fulltext_xml_available=True)
    monkeypatch.setattr(
        "vwf_agent.orchestrator.LiteratureRetriever.retrieve",
        lambda *_, **__: SimpleNamespace(ok=True, mode="online_live", warnings=[], records=[record]),
    )
    target_ps3_quote = (
        "In vitro recombinant VWF binding assay for c.3835G>A showed reduced binding "
        "versus wild-type control."
    )
    text = f"{OTHER_PHASE_QUOTE} {VALID_QUOTE} {target_ps3_quote}"
    xml = f"<article><sec><title>Discussion</title><p>{text.replace('>', '&gt;')}</p></sec></article>"
    cache = CheckpointStore(config.output_dir / "state.sqlite3")
    cache.cache_put(f"epmc_fulltext_xml:{pmcid}", "epmc_fulltext_xml", {"xml": xml})
    hit, = slice_fulltext_xml_for_allele(xml, allele=TARGET, pmid=pmid, pmcid=pmcid).allele_matched_hits
    items = [
        _evidence(hit, "35505650-E1", "PM3", OTHER_PHASE_QUOTE, phase_status="UNCONFIRMED"),
        _evidence(hit, "target-pm3", "PM3", VALID_QUOTE, phase_status="UNCONFIRMED"),
        _evidence(
            hit, "target-ps3", "PS3",
            target_ps3_quote,
            phase_status="UNCONFIRMED", functional_controls_adequate=True,
        ),
    ]
    response = ExtractionBundle(source_pmid=pmid, evidence_items=items, cases=[]).model_dump_json()
    calls = []

    def create(**kwargs):
        calls.append(kwargs)
        return SimpleNamespace(choices=[SimpleNamespace(message=SimpleNamespace(content=response), finish_reason="stop")])

    _fake_gateway(monkeypatch, create)
    for _ in range(2):
        result = run_end_to_end_pilot(config)
        card, = result.cards_06a
        assert [e.evidence_id for e in card.adopted_evidence] == ["target-ps3"]
        held = {e.evidence_id: e for e in card.excluded_evidence if e.code == "PM3"}
        assert {k: e.exclusion_reason for k, e in held.items()} == {
            "35505650-E1": QUOTE_ALLELE_MISMATCH, "target-pm3": PM3_PHASE_UNCONFIRMED,
        }
        assert all(e.depends_on_unconfirmed_phase and e.adopted is False for e in held.values())
        reviews = json.loads((config.output_dir / "review_conflict_log.json").read_text())
        for evidence_id in held:
            assert any(evidence_id in r["missing_evidence"] and PM3_PHASE_UNCONFIRMED in r["conflict_categories"] for r in reviews)
    assert len(calls) == 1


def _fake_gateway(monkeypatch, create) -> GatewayRouteSpec:
    monkeypatch.setenv("VWF_LLM_BASE_URL", "https://boyu.example/v1")
    monkeypatch.setenv("VWF_LLM_MODEL", "deepseek-v4.1-flash")
    monkeypatch.setenv("VWF_LLM_TIMEOUT", "90.0")
    monkeypatch.setenv("VWF_LLM_API_KEY_ENV", "BOYU_API_KEY")
    monkeypatch.setenv("BOYU_API_KEY", "unit-test-credential")

    def client(**kwargs):
        assert kwargs["base_url"] == "https://boyu.example/v1"
        assert kwargs["timeout"] == 90.0
        assert kwargs["max_retries"] == 0
        return SimpleNamespace(chat=SimpleNamespace(completions=SimpleNamespace(create=create)))

    monkeypatch.setitem(sys.modules, "openai", SimpleNamespace(OpenAI=client))
    return GatewayRouteSpec.from_env()


@pytest.mark.parametrize("scenario", ["transient", "persistent", "quota", "previous_success", "changed_slice"])
def test_targeted_retry_is_bounded_and_preserves_failed_status(monkeypatch, scenario: str) -> None:
    replay = runpy.run_path(str(Path(__file__).resolve().parents[1] / "scripts" / "replay_phase33.py"))
    retry = replay["_retry_slice"]
    pauses = []
    monkeypatch.setattr(replay["time"], "sleep", pauses.append)
    hit = _paragraph(VALID_QUOTE)
    calls = []

    class APIConnectionError(Exception):
        pass

    class PermissionDeniedError(Exception):
        status_code = 403
        code = "insufficient_user_quota"

    def create(**kwargs):
        calls.append(kwargs)
        assert kwargs["model"] == "deepseek-v4.1-flash"
        assert kwargs["max_tokens"] == 8192
        assert kwargs["extra_body"] == {"thinking": {"type": "disabled"}}
        if scenario == "quota":
            raise PermissionDeniedError("403 insufficient_user_quota")
        if scenario == "persistent" or len(calls) == 1:
            raise APIConnectionError("Connection error.") from ConnectionResetError()
        payload = ExtractionBundle(source_pmid=hit.pmid, evidence_items=[], cases=[]).model_dump_json()
        return SimpleNamespace(choices=[SimpleNamespace(message=SimpleNamespace(content=payload), finish_reason="stop")])

    route = _fake_gateway(monkeypatch, create)
    _, prior = extract_from_text_with_llm(
        call_key="prior-slice", source_pmid=hit.pmid, allele_key=hit.allele_key,
        passage_text=hit.verbatim_text, source_locator=hit.locator, route=route,
    )
    prior = prior.model_copy(update={"status": "TECHNICAL_UNSCORED", "error_code": "APIConnectionError"})
    if scenario in {"previous_success", "changed_slice"}:
        if scenario == "previous_success":
            prior = prior.model_copy(update={"status": "COMPLETE", "error_code": None})
        else:
            hit = hit.model_copy(update={"verbatim_text": "Changed slice text"})
        with pytest.raises(ValueError):
            retry(prior, hit, route)
        assert not calls
        return

    bundle, receipts = retry(prior, hit, route)
    expected_calls = 1 if scenario == "quota" else 2
    assert len(calls) == len(receipts) == expected_calls
    assert len(pauses) == expected_calls - 1
    assert [r.call_key for r in receipts] == [f"prior-slice:connection-retry{i}" for i in range(1, expected_calls + 1)]
    if scenario == "transient":
        assert bundle is not None and receipts[-1].status == "COMPLETE"
    else:
        assert bundle is None and receipts[-1].status == "TECHNICAL_UNSCORED"
        expected = "insufficient_user_quota" if scenario == "quota" else "APIConnectionError"
        assert receipts[-1].error_code == expected
        assert receipts[-1].error_message
