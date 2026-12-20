"""Expert review writeback boundary and immutability tests."""

from __future__ import annotations

import json
from pathlib import Path
import socket
import urllib.request

import pytest
from pydantic import ValidationError

from vwf_agent.review_writeback import (
    ReviewDecision,
    apply_review_writeback,
    load_review_decisions,
)
from vwf_agent.schemas import (
    CaseSubtypeCard06B,
    EvidenceItem,
    PathogenicityCard06A,
    ReviewConflictLogEntry,
)
from vwf_agent.store import sha256_file

ALLELE = "NM_000552.5:c.4277G>C"
CARD_ID = f"{ALLELE}|VWD_2M|AD"
OTHER_ALLELE = "NM_000552.5:c.3835G>A"
OTHER_CARD_ID = f"{OTHER_ALLELE}|VWD_1|AD"
CASE_UID = "SYNTHETIC_CASE_1"
SIGNED_AT = "2026-12-20T09:00:00+08:00"


def _decision(**updates):
    return {
        "target_type": "VARIANT_06A",
        "target_id": CARD_ID,
        "reviewer_1_opinion": "VUS",
        "reviewer_2_opinion": "VUS",
        "arbitration_note": None,
        "final_signed_conclusion": "VUS",
        "signed_by": "SYNTHETIC_TEST_ONLY_REVIEWER",
        "signed_at_iso": SIGNED_AT,
        "review_record_type": "SYNTHETIC_TEST_ONLY",
        **updates,
    }


def _card(allele_key, card_id):
    evidence = EvidenceItem(
        evidence_id="SYNTHETIC_EVIDENCE", allele_key=allele_key,
        category="COMPUTATIONAL", code="PP3_Supporting", direction="PATHOGENIC",
        strength="SUPPORTING", dedup_entity_key="SYNTHETIC_PREDICTOR",
        source_type="PREDICTOR", source_locator="synthetic input row",
        adopted=True,
    )
    rejected = evidence.model_copy(update={
        "evidence_id": "SYNTHETIC_HELD", "adopted": False,
        "exclusion_reason": "SYNTHETIC_TEST_ONLY",
    })
    return PathogenicityCard06A(
        card_id=card_id, allele_key=allele_key,
        disease_subtype="VWD_2M", inheritance_mode="AD",
        rule_set_id="CLINGEN_VWD_GN081_V1_0", rule_version="v1.0",
        rule_auto_executable=True,
        adopted_evidence=[evidence], excluded_evidence=[rejected],
        combination_path="SYNTHETIC_TEST_ONLY", candidate_class="VUS",
        status="NEEDS_HUMAN_REVIEW", tavtigian_points=1,
        conflicts=["SYNTHETIC_CONFLICT"], human_review_required=True,
        human_review_reasons=["SYNTHETIC_REVIEW_REASON"],
    )


def _review(entry_id, target_type, target_id):
    return ReviewConflictLogEntry(
        entry_id=entry_id, target_type=target_type, target_id=target_id,
        conflict_categories=["SYNTHETIC_CONFLICT"],
        agent_candidate="SYNTHETIC_AI_CANDIDATE",
        missing_evidence=["SYNTHETIC_MISSING"],
        rule_version="v1.0", created_at_iso=SIGNED_AT,
    ).model_dump(mode="json")


@pytest.fixture
def baseline(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    case = CaseSubtypeCard06B(
        case_uid=CASE_UID, cohort_id="SYNTHETIC_TEST_ONLY",
        allele_keys=[ALLELE], agent_candidate_subtype="NEEDS_REVIEW",
        confidence="NEEDS_REVIEW", source_locator="synthetic table",
        human_review_required=True,
    )
    cards = [_card(ALLELE, CARD_ID).model_dump(), _card(OTHER_ALLELE, OTHER_CARD_ID).model_dump()]
    # Older artifacts may omit signoff fields introduced after their export.
    for card in cards:
        card["expert_signoff"].pop("review_record_type", None)
        card["expert_signoff"].pop("signed_by", None)
    reviews = [
        _review("REV-1", "VARIANT_06A", CARD_ID),
        _review("REV-2", "VARIANT_06A", ALLELE),
        _review("REV-3", "VARIANT_06A", OTHER_CARD_ID),
        _review("REV-4", "VARIANT_06A", "technical-call-key"),
        _review("REV-5", "CASE_06B", CASE_UID),
    ]
    for entry in reviews:
        for field in ("signed_by", "signed_at_iso", "review_record_type"):
            entry.pop(field, None)
    files = {
        "variant_evidence_cards.json": cards,
        "review_conflict_log.json": reviews,
        "case_family_evidence_table.json": [case.model_dump()],
        "e2e_audit_summary.json": {"run_id": "synthetic", "candidate_upgrade_count": 0},
        "receipts.json": [],
        "manifest.json": {"run_id": "synthetic"},
    }
    for name, payload in files.items():
        (source / name).write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
    return source


def _load(directory, name):
    return json.loads((directory / name).read_text(encoding="utf-8"))


def _hashes(directory):
    return {path.name: sha256_file(path) for path in directory.iterdir() if path.is_file()}


def test_normal_signature_updates_target_card_and_both_log_aliases(baseline, tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("Review writeback attempted a prohibited external call or dotenv read")

    monkeypatch.setattr(urllib.request, "urlopen", forbidden)
    monkeypatch.setattr(socket.socket, "connect", forbidden)
    monkeypatch.setattr("vwf_agent.llm_extractor.extract_from_text_with_llm", forbidden)
    monkeypatch.setattr("vwf_agent.env_loader.load_dotenv_if_present", forbidden)
    decision_file = tmp_path / "decisions.json"
    decision_file.write_text(json.dumps(_decision(
        target_id=ALLELE,
        reviewer_2_opinion="LP",
        arbitration_note="SYNTHETIC_TEST_ONLY: disagreement resolved to VUS.",
    )), encoding="utf-8")
    decisions = load_review_decisions(decision_file)
    output = tmp_path / "signed"
    audit = apply_review_writeback(baseline, decisions, output)
    cards = _load(output, "variant_evidence_cards.json")
    signoff = cards[0]["expert_signoff"]
    assert signoff["signed_off"]
    assert signoff["signed_by"] == "SYNTHETIC_TEST_ONLY_REVIEWER"
    assert signoff["timestamp_iso"] == SIGNED_AT
    assert signoff["final_conclusion"] == "VUS"
    assert signoff["reviewer_2_conclusion"] == "LP"
    assert signoff["review_record_type"] == "SYNTHETIC_TEST_ONLY"
    log = _load(output, "review_conflict_log.json")
    for entry in log[:2]:
        assert entry["final_signed_conclusion"] == "VUS"
        assert entry["signed_by"] == signoff["signed_by"]
        assert entry["signed_at_iso"] == SIGNED_AT
        assert entry["arbitration_note"] == decisions[0].arbitration_note
        assert entry["review_record_type"] == "SYNTHETIC_TEST_ONLY"
    assert log[2:] == _load(baseline, "review_conflict_log.json")[2:]
    assert cards[1] == _load(baseline, "variant_evidence_cards.json")[1]
    assert audit["changed_variant_card_count"] == 1
    assert audit["changed_review_entry_count"] == 2
    assert audit["changed_entry_count"] == 3
    assert audit["llm_calls"] == audit["source_http_calls"] == 0
    assert audit["source_unchanged"]
    assert audit["source_file_sha256"] == _hashes(baseline)
    assert audit["target_file_sha256"] == {
        name: digest for name, digest in _hashes(output).items() if name != "writeback_audit.json"
    }
    assert _load(output, "writeback_audit.json") == audit


@pytest.mark.parametrize("target", ["missing-target", "technical-call-key"])
def test_unknown_target_id_is_rejected_without_writing(baseline, tmp_path, target):
    before = _hashes(baseline)
    output = tmp_path / "invalid"
    decision = ReviewDecision.model_validate(_decision(target_id=target))
    with pytest.raises(ValueError, match="REVIEW_TARGET_NOT_FOUND"):
        apply_review_writeback(baseline, decision, output)
    assert not output.exists()
    assert _hashes(baseline) == before


@pytest.mark.parametrize("field", ["target_id", "signed_by", "final_signed_conclusion"])
@pytest.mark.parametrize("invalid", [None, "  "])
def test_missing_or_blank_required_signature_field_is_rejected(field, invalid):
    payload = _decision()
    if invalid is None:
        payload.pop(field)
    else:
        payload[field] = invalid
    with pytest.raises(ValidationError):
        ReviewDecision.model_validate(payload)


def test_disagreement_without_arbitration_is_rejected():
    with pytest.raises(ValidationError, match="REVIEW_DISAGREEMENT_REQUIRES_ARBITRATION"):
        ReviewDecision.model_validate(_decision(
            reviewer_2_opinion="LP", arbitration_note="  ",
        ))
    # Whitespace and capitalization alone do not constitute a disagreement.
    ReviewDecision.model_validate(_decision(reviewer_2_opinion=" vus "))


def test_ai_candidate_evidence_and_unrelated_files_are_immutable(baseline, tmp_path):
    original = _hashes(baseline)
    old_cards = _load(baseline, "variant_evidence_cards.json")
    old_log = _load(baseline, "review_conflict_log.json")
    decision = ReviewDecision.model_validate(_decision(final_signed_conclusion="LP"))
    output = tmp_path / "signed"
    audit = apply_review_writeback(baseline, decision, output)
    new_cards = _load(output, "variant_evidence_cards.json")
    for before, after in zip(old_cards, new_cards):
        assert {k: v for k, v in before.items() if k != "expert_signoff"} == {
            k: v for k, v in after.items() if k != "expert_signoff"
        }
    assert new_cards[0]["candidate_class"] == "VUS"
    assert new_cards[0]["status"] == "NEEDS_HUMAN_REVIEW"
    assert new_cards[0]["expert_signoff"]["final_conclusion"] == "LP"
    assert new_cards[0]["expert_signoff"]["disposition"] == "APPROVED_WITH_MODIFICATIONS"
    for before, after in zip(old_log, _load(output, "review_conflict_log.json")):
        for key in ("agent_candidate", "conflict_categories", "missing_evidence", "created_at_iso", "rule_version"):
            assert before[key] == after[key]
    assert audit["ai_payload_immutable"] and audit["original_review_context_immutable"]
    assert _hashes(baseline) == original
    assert set(audit["changed_files"]) == {"variant_evidence_cards.json", "review_conflict_log.json"}
    for name, digest in original.items():
        if name not in audit["changed_files"]:
            assert sha256_file(output / name) == digest
    with pytest.raises(ValueError, match="REVIEW_OUTPUT_MUST_BE_SEPARATE_FROM_SOURCE"):
        apply_review_writeback(baseline, decision, baseline)


def test_idempotent_reapplication_preserves_payload_hashes(baseline, tmp_path):
    decision = ReviewDecision.model_validate(_decision())
    first, second = tmp_path / "signed", tmp_path / "signed-again"
    initial = apply_review_writeback(baseline, decision, first)
    repeated = apply_review_writeback(first, decision, second)
    assert repeated["changed_entry_count"] == 0
    assert repeated["changed_files"] == []
    assert repeated["source_sha256"] == repeated["target_sha256"] == initial["target_sha256"]
    assert repeated["source_previous_writeback_audit_sha256"] == sha256_file(first / "writeback_audit.json")
    assert len(_load(first, "review_conflict_log.json")) == len(_load(second, "review_conflict_log.json"))
    with pytest.raises(FileExistsError):
        apply_review_writeback(baseline, decision, first)


def test_case_review_respects_allowed_file_boundary(baseline, tmp_path):
    decision = ReviewDecision.model_validate(_decision(
        target_type="CASE_06B", target_id=CASE_UID, final_signed_conclusion="TYPE_2M",
    ))
    output = tmp_path / "case-review"
    audit = apply_review_writeback(baseline, decision, output)
    assert audit["changed_variant_card_count"] == 0
    assert audit["changed_review_entry_count"] == 1
    assert audit["changed_files"] == ["review_conflict_log.json"]
    assert _load(output, "review_conflict_log.json")[-1]["final_signed_conclusion"] == "TYPE_2M"
    for file in ("case_family_evidence_table.json", "variant_evidence_cards.json"):
        assert (output / file).read_bytes() == (baseline / file).read_bytes()


def test_ambiguous_allele_target_and_invalid_batch_are_atomic(baseline, tmp_path):
    path = baseline / "variant_evidence_cards.json"
    cards = _load(baseline, path.name)
    another = dict(cards[0])
    another["card_id"] = CARD_ID + "|alternate-scope"
    cards.append(another)
    path.write_text(json.dumps(cards), encoding="utf-8")
    before = _hashes(baseline)
    output = tmp_path / "invalid"
    ambiguous = ReviewDecision.model_validate(_decision(target_id=ALLELE))
    with pytest.raises(ValueError, match="REVIEW_TARGET_AMBIGUOUS"):
        apply_review_writeback(baseline, ambiguous, output)
    valid = ReviewDecision.model_validate(_decision(target_id=CARD_ID))
    missing = ReviewDecision.model_validate(_decision(target_id="absent"))
    with pytest.raises(ValueError, match="REVIEW_TARGET_NOT_FOUND"):
        apply_review_writeback(baseline, [valid, missing], output)
    assert not output.exists()
    assert _hashes(baseline) == before


def test_existing_card_without_conflict_entry_gets_one_review_record(baseline, tmp_path):
    path = baseline / "review_conflict_log.json"
    original_log = _load(baseline, path.name)
    path.write_text(json.dumps(original_log[2:]), encoding="utf-8")
    output = tmp_path / "new-review"
    decision = ReviewDecision.model_validate(_decision())
    audit = apply_review_writeback(baseline, decision, output)
    log = _load(output, path.name)
    assert len(log) == len(original_log[2:]) + 1
    assert log[-1]["target_id"] == CARD_ID
    assert log[-1]["final_signed_conclusion"] == "VUS"
    assert audit["changed_review_entry_count"] == 1
    again = tmp_path / "repeated"
    assert apply_review_writeback(output, decision, again)["changed_entry_count"] == 0
