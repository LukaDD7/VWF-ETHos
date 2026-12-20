"""Deterministic expert review writeback for immutable assessment snapshots."""

from __future__ import annotations

from copy import deepcopy
from datetime import datetime
import json
from pathlib import Path
import tempfile
from typing import Literal

from pydantic import field_validator, model_validator

from .schemas import (
    CaseSubtypeCard06B,
    ExpertSignoff,
    PathogenicityCard06A,
    ReviewConflictLogEntry,
    ReviewRecordType,
    Wire,
)
from .store import sha256_bytes

_VARIANTS = "variant_evidence_cards.json"
_CASES = "case_family_evidence_table.json"
_REVIEW_LOG = "review_conflict_log.json"
_AUDIT = "writeback_audit.json"
_REVIEW_FIELDS = (
    "reviewer_1_opinion", "reviewer_2_opinion", "arbitration_note",
    "final_signed_conclusion", "signed_by", "signed_at_iso", "review_record_type",
)


def _normalized_opinion(value: str) -> str:
    return " ".join(value.split()).casefold()


class ReviewDecision(Wire):
    """An explicit, signed decision about a real variant or case review target."""

    target_type: Literal["VARIANT_06A", "CASE_06B"]
    target_id: str
    reviewer_1_opinion: str | None = None
    reviewer_2_opinion: str | None = None
    arbitration_note: str | None = None
    final_signed_conclusion: str
    signed_by: str
    signed_at_iso: str
    review_record_type: ReviewRecordType = "HUMAN_REVIEW"

    @field_validator("target_id", "final_signed_conclusion", "signed_by", "signed_at_iso")
    @classmethod
    def _required_text(cls, value: str) -> str:
        value = value.strip()
        if not value:
            raise ValueError("REVIEW_REQUIRED_FIELD_EMPTY")
        return value

    @field_validator("reviewer_1_opinion", "reviewer_2_opinion", "arbitration_note")
    @classmethod
    def _optional_text(cls, value: str | None) -> str | None:
        if value is None:
            return None
        return value.strip() or None

    @field_validator("signed_at_iso")
    @classmethod
    def _timestamp(cls, value: str) -> str:
        try:
            datetime.fromisoformat(value)
        except ValueError as exc:
            raise ValueError("REVIEW_SIGNED_AT_INVALID_ISO_DATETIME") from exc
        if "T" not in value and " " not in value:
            raise ValueError("REVIEW_SIGNED_AT_REQUIRES_TIME")
        return value

    @model_validator(mode="after")
    def _require_arbitration(self) -> ReviewDecision:
        if (
            self.reviewer_1_opinion and self.reviewer_2_opinion
            and _normalized_opinion(self.reviewer_1_opinion) != _normalized_opinion(self.reviewer_2_opinion)
            and not self.arbitration_note
        ):
            raise ValueError("REVIEW_DISAGREEMENT_REQUIRES_ARBITRATION")
        return self


def load_review_decisions(path: Path) -> list[ReviewDecision]:
    """Read a single JSON decision or an array of decisions."""
    path = path.resolve()
    if path.name == ".env" or path.name.startswith(".env."):
        raise ValueError("Review decisions must be supplied as JSON")
    payload = json.loads(path.read_text(encoding="utf-8"))
    rows = payload if isinstance(payload, list) else [payload]
    if not rows:
        raise ValueError("REVIEW_DECISION_LIST_EMPTY")
    return [ReviewDecision.model_validate(row) for row in rows]


def _snapshot(directory: Path) -> dict[str, bytes]:
    """Take a byte-for-byte snapshot of local output artifacts."""
    if not directory.is_dir():
        raise FileNotFoundError(f"Review source directory does not exist: {directory}")
    files = {}
    for path in sorted(directory.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"Review source contains a symbolic link: {path.name}")
        if path.name == ".env" or path.name.startswith(".env."):
            raise ValueError("Review source contains a dotenv file")
        if path.is_file():
            files[path.relative_to(directory).as_posix()] = path.read_bytes()
    return files


def _file_hashes(files: dict[str, bytes]) -> dict[str, str]:
    # A prior writeback audit is linked separately. Excluding the audit itself
    # avoids a self-referential hash and enables comparison of payload snapshots.
    return {name: sha256_bytes(data) for name, data in sorted(files.items()) if name != _AUDIT}


def _snapshot_hash(hashes: dict[str, str]) -> str:
    return sha256_bytes(json.dumps(hashes, sort_keys=True, separators=(",", ":")).encode("utf-8"))


def _encode(value: object) -> bytes:
    return (json.dumps(value, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


def _resolve_target(
    decision: ReviewDecision, variants: list[dict], cases: list[dict],
) -> tuple[dict, set[str]]:
    """Resolve actual target identity and unambiguous review-log aliases."""
    if decision.target_type == "VARIANT_06A":
        matches = [
            card for card in variants
            if decision.target_id in {card["card_id"], card["allele_key"]}
        ]
        id_field = "card_id"
    else:
        matches = [card for card in cases if card["case_uid"] == decision.target_id]
        id_field = "case_uid"
    if not matches:
        raise ValueError(f"REVIEW_TARGET_NOT_FOUND:{decision.target_type}:{decision.target_id}")
    if len(matches) != 1:
        raise ValueError(f"REVIEW_TARGET_AMBIGUOUS:{decision.target_type}:{decision.target_id}")
    card = matches[0]
    aliases = {card[id_field]}
    if decision.target_type == "VARIANT_06A" and sum(
        row["allele_key"] == card["allele_key"] for row in variants
    ) == 1:
        aliases.add(card["allele_key"])
    return card, aliases


def _new_review_entry(decision: ReviewDecision, card: dict, target_id: str) -> dict:
    """Create a target-specific signoff record if no conflict entry exists yet."""
    entry_id = "WRITEBACK-" + sha256_bytes(
        f"{decision.target_type}:{target_id}".encode("utf-8")
    )[:16]
    if decision.target_type == "VARIANT_06A":
        agent_candidate = f"{card['candidate_class']} ({card['status']}; {card['combination_path']})"
        categories = list(dict.fromkeys(card.get("conflicts", []) + card.get("human_review_reasons", [])))
        missing = card.get("missing_evidence", [])
        version = f"{card['rule_set_id']}:{card['rule_version']}"
    else:
        agent_candidate = f"{card['agent_candidate_subtype']} ({card['confidence']})"
        categories = card.get("human_review_reasons", [])
        missing = card.get("missing_tests", [])
        version = "ASH_ISTH_NHF_WFH_2021"
    return ReviewConflictLogEntry(
        entry_id=entry_id,
        target_type=decision.target_type,
        target_id=target_id,
        conflict_categories=categories,
        agent_candidate=agent_candidate,
        missing_evidence=missing,
        rule_version=version,
        created_at_iso=decision.signed_at_iso,
    ).model_dump(mode="json")


def _signoff(card: dict, decision: ReviewDecision) -> dict:
    prior = dict(card.get("expert_signoff") or {})
    prior.update({
        "signed_off": True,
        "reviewer_1_conclusion": decision.reviewer_1_opinion,
        "reviewer_2_conclusion": decision.reviewer_2_opinion,
        "final_conclusion": decision.final_signed_conclusion,
        "disposition": (
            "APPROVED" if _normalized_opinion(card["candidate_class"])
            == _normalized_opinion(decision.final_signed_conclusion)
            else "APPROVED_WITH_MODIFICATIONS"
        ),
        "rationale": decision.arbitration_note,
        "timestamp_iso": decision.signed_at_iso,
        "signed_by": decision.signed_by,
        "review_record_type": decision.review_record_type,
    })
    ExpertSignoff.model_validate(prior)
    return prior


def apply_review_writeback(
    source_dir: Path,
    decisions: ReviewDecision | list[ReviewDecision],
    output_dir: Path,
) -> dict:
    """Write signed review data to a fresh snapshot and audit its immutable AI payload.

    VARIANT_06A decisions update the variant card's expert_signoff and its review
    log entries. CASE_06B decisions address the corresponding review entries;
    the case evidence table remains an input artifact.
    """
    source_dir = source_dir.resolve()
    output_dir = output_dir.resolve()
    if (
        output_dir == source_dir
        or source_dir in output_dir.parents
        or output_dir in source_dir.parents
    ):
        raise ValueError("REVIEW_OUTPUT_MUST_BE_SEPARATE_FROM_SOURCE")
    if output_dir.exists():
        raise FileExistsError(f"Review output already exists: {output_dir}")

    decision_list = decisions if isinstance(decisions, list) else [decisions]
    # Revalidate model instances as well, including ones constructed without validation.
    decision_list = [ReviewDecision.model_validate(decision.model_dump()) for decision in decision_list]
    if not decision_list:
        raise ValueError("REVIEW_DECISION_LIST_EMPTY")
    if len({decision.review_record_type for decision in decision_list}) != 1:
        raise ValueError("SYNTHETIC_TEST_ONLY decisions require their own output snapshot")

    source = _snapshot(source_dir)
    for required in (_VARIANTS, _REVIEW_LOG):
        if required not in source:
            raise FileNotFoundError(f"Review source is missing {required}")
    before_variants = json.loads(source[_VARIANTS])
    before_reviews = json.loads(source[_REVIEW_LOG])
    cases = json.loads(source[_CASES]) if _CASES in source else []
    for card in before_variants:
        PathogenicityCard06A.model_validate(card)
    for card in cases:
        CaseSubtypeCard06B.model_validate(card)
    for entry in before_reviews:
        ReviewConflictLogEntry.model_validate(entry)
    entry_ids = {entry["entry_id"] for entry in before_reviews}
    if len(entry_ids) != len(before_reviews):
        raise ValueError("REVIEW_SOURCE_DUPLICATE_ENTRY_ID")

    variants = deepcopy(before_variants)
    reviews = deepcopy(before_reviews)
    resolved: dict[tuple[str, str], tuple[ReviewDecision, dict, set[str]]] = {}
    for decision in decision_list:
        card, aliases = _resolve_target(decision, variants, cases)
        target_id = card["card_id"] if decision.target_type == "VARIANT_06A" else card["case_uid"]
        key = (decision.target_type, target_id)
        if key in resolved:
            previous = resolved[key][0]
            if previous.model_dump(exclude={"target_id"}) != decision.model_dump(exclude={"target_id"}):
                raise ValueError(f"REVIEW_CONFLICTING_DECISIONS_FOR_TARGET:{target_id}")
        else:
            resolved[key] = (decision, card, aliases)

    for (target_type, target_id), (decision, card, aliases) in resolved.items():
        entries = [
            entry for entry in reviews
            if entry["target_type"] == target_type and entry["target_id"] in aliases
        ]
        if not entries:
            entry = _new_review_entry(decision, card, target_id)
            if entry["entry_id"] in entry_ids:
                raise ValueError("REVIEW_ENTRY_ID_COLLISION")
            entry_ids.add(entry["entry_id"])
            reviews.append(entry)
            entries = [entry]
        updates = decision.model_dump(include=set(_REVIEW_FIELDS), mode="json")
        for entry in entries:
            entry.update(updates)
            ReviewConflictLogEntry.model_validate(entry)

        if target_type == "VARIANT_06A":
            card["expert_signoff"] = _signoff(card, decision)
            PathogenicityCard06A.model_validate(card)

    # Verify all original AI fields and pre-existing review context are immutable.
    def ai_payload(card: dict) -> dict:
        return {key: value for key, value in card.items() if key != "expert_signoff"}

    def review_context(entry: dict) -> dict:
        return {key: value for key, value in entry.items() if key not in _REVIEW_FIELDS}

    if [ai_payload(card) for card in variants] != [ai_payload(card) for card in before_variants]:
        raise RuntimeError("REVIEW_AI_PAYLOAD_CHANGED")
    if [review_context(entry) for entry in reviews[:len(before_reviews)]] != [
        review_context(entry) for entry in before_reviews
    ]:
        raise RuntimeError("REVIEW_ORIGINAL_CONTEXT_CHANGED")

    changed_cards = [
        new["card_id"] for old, new in zip(before_variants, variants) if old != new
    ]
    before_review_by_id = {entry["entry_id"]: entry for entry in before_reviews}
    changed_entries = [
        entry["entry_id"] for entry in reviews if before_review_by_id.get(entry["entry_id"]) != entry
    ]
    target = {name: data for name, data in source.items() if name != _AUDIT}
    if changed_cards:
        target[_VARIANTS] = _encode(variants)
    if changed_entries:
        target[_REVIEW_LOG] = _encode(reviews)

    source_hashes = _file_hashes(source)
    target_hashes = _file_hashes(target)
    changed_files = [name for name in target_hashes if target_hashes[name] != source_hashes[name]]
    decision_payload = [decision.model_dump(mode="json") for decision in decision_list]
    audit = {
        "source_directory": str(source_dir),
        "target_directory": str(output_dir),
        "snapshot_hash_scope": "Sorted relative file paths and SHA-256 digests, excluding writeback_audit.json",
        "source_sha256": _snapshot_hash(source_hashes),
        "target_sha256": _snapshot_hash(target_hashes),
        "source_file_sha256": source_hashes,
        "target_file_sha256": target_hashes,
        "source_previous_writeback_audit_sha256": sha256_bytes(source[_AUDIT]) if _AUDIT in source else None,
        "decision_sha256": sha256_bytes(_encode(decision_payload)),
        "review_record_type": decision_list[0].review_record_type,
        "decisions": decision_payload,
        "decision_count": len(decision_list),
        "resolved_target_count": len(resolved),
        "changed_variant_card_count": len(changed_cards),
        "changed_review_entry_count": len(changed_entries),
        "changed_entry_count": len(changed_cards) + len(changed_entries),
        "changed_variant_card_ids": changed_cards,
        "changed_review_entry_ids": changed_entries,
        "changed_files": changed_files,
        "ai_payload_immutable": True,
        "original_review_context_immutable": True,
        "source_unchanged": True,
        "llm_calls": 0,
        "source_http_calls": 0,
    }

    # Validate the entire batch before publishing any output directory.
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".review-writeback-", dir=output_dir.parent) as temporary:
        staged = Path(temporary) / "snapshot"
        staged.mkdir()
        for name, data in target.items():
            path = staged / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        if _file_hashes(_snapshot(staged)) != target_hashes:
            raise RuntimeError("REVIEW_TARGET_HASH_VERIFICATION_FAILED")
        if _snapshot(source_dir) != source:
            raise RuntimeError("REVIEW_SOURCE_CHANGED_DURING_WRITEBACK")
        (staged / _AUDIT).write_bytes(_encode(audit))
        if output_dir.exists():
            raise FileExistsError(f"Review output already exists: {output_dir}")
        staged.rename(output_dir)
    return audit
