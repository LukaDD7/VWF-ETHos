"""Isolated LLM extraction adapter + deterministic case/family deduplication.

Design principles (aligned with PDAC v3.0):
- Default execution is DRY_RUN / deterministic (0 external LLM calls).
- Live LLM execution requires explicit `execute=True` and a valid
  `GatewayRouteSpec` (OpenAI-compatible endpoint, API key from env var,
  never DashScope, never hardcoded secrets).
- Every LLM call emits a SHA-256 `TechnicalCallReceipt`.
- LLM NEVER computes ACMG/ClinGen rules or 2021 VWD guideline thresholds; it
  only proposes strictly typed candidate `EvidenceItem` / `CaseFamilyRecord`
  objects bound to verbatim quotes and locators.
"""

from __future__ import annotations

import json
import os
import re
import time
from typing import Any

from pydantic import ValidationError

from .env_loader import redact_secret_values
from .schemas import (
    CaseFamilyRecord,
    EvidenceItem,
    GatewayRouteSpec,
    TechnicalCallReceipt,
    Wire,
)
from .store import sha256_bytes


class ExtractionBundle(Wire):
    """Strict schema returned by the isolated LLM literature extractor."""

    source_pmid: str
    evidence_items: list[EvidenceItem]
    cases: list[CaseFamilyRecord]


_DETERMINISTIC_CRITERIA = {"BA1", "BS1", "PM2", "PM2_SUPPORTING", "PP3", "BP4"}
_QUOTA_FAILURE_MARKERS = (
    "insufficient_user_quota",
    "insufficient quota",
    "quota exhausted",
    "quota_exhausted",
    "quota exceeded",
    "quota_exceeded",
    "out of quota",
    "quota depleted",
    "额度不足",
    "余额不足",
)


def _quota_failure_code(exc: Exception) -> str | None:
    """Recognize explicit quota exhaustion from permission/403 API failures."""
    is_forbidden = getattr(exc, "status_code", None) == 403 or type(exc).__name__ == "PermissionDeniedError"
    if not is_forbidden:
        return None

    parts = [str(exc), str(getattr(exc, "code", "")), str(getattr(exc, "body", ""))]
    message = " ".join(parts).casefold()
    matching_marker = next(
        (marker for marker in _QUOTA_FAILURE_MARKERS if marker in message),
        None,
    )
    if matching_marker is None:
        return None
    if matching_marker == "insufficient_user_quota":
        return "insufficient_user_quota"
    return "QUOTA_EXHAUSTED"


def _normalized_quote_text(text: str) -> str:
    """Normalize whitespace and punctuation for conservative quote matching."""
    return " ".join(re.findall(r"[a-z0-9]+", text.casefold()))


def _has_supported_quote(quote: str, passage_text: str) -> bool:
    normalized_quote = _normalized_quote_text(quote)
    normalized_passage = _normalized_quote_text(passage_text)
    if not normalized_quote:
        return False
    if normalized_quote in normalized_passage:
        return True

    quote_tokens = normalized_quote.split()
    passage_tokens = normalized_passage.split()
    if not quote_tokens or not passage_tokens:
        return False

    longest_contiguous_match = 0
    for passage_start in range(len(passage_tokens)):
        for quote_start in range(len(quote_tokens)):
            match_length = 0
            while (
                passage_start + match_length < len(passage_tokens)
                and quote_start + match_length < len(quote_tokens)
                and passage_tokens[passage_start + match_length]
                == quote_tokens[quote_start + match_length]
            ):
                match_length += 1
            longest_contiguous_match = max(longest_contiguous_match, match_length)
    return longest_contiguous_match / len(quote_tokens) >= 0.6


def verify_extraction_bundle(
    bundle: ExtractionBundle,
    *,
    target_allele_key: str,
    passage_text: str,
    source_locator: str,
) -> tuple[ExtractionBundle, list[str]]:
    """Filter unsupported extraction claims and stamp passage provenance."""
    accepted_evidence: list[EvidenceItem] = []
    warnings: list[str] = []

    for index, item in enumerate(bundle.evidence_items):
        rejection: str | None = None
        criterion_code = item.code.strip().upper()
        criterion_base = criterion_code.split("_", maxsplit=1)[0]
        if item.allele_key != target_allele_key:
            rejection = "ALLELE_KEY_MISMATCH"
        elif criterion_code in _DETERMINISTIC_CRITERIA or criterion_base in {
            "BA1",
            "BS1",
            "PM2",
            "PP3",
            "BP4",
        }:
            rejection = "DETERMINISTIC_CRITERION_OWNED_BY_ADAPTER"
        elif item.category == "DATABASE_LABEL":
            rejection = "DATABASE_LABEL_NOT_EXTRACTABLE_SCORING_EVIDENCE"
        elif item.source_pmid and item.source_pmid != bundle.source_pmid:
            rejection = "SOURCE_PMID_MISMATCH"
        elif item.source_locator.strip() and item.source_locator.strip() != source_locator.strip():
            rejection = "SOURCE_LOCATOR_MISMATCH"
        elif not item.verbatim_quote or not item.verbatim_quote.strip():
            rejection = "EMPTY_VERBATIM_QUOTE"
        elif not _has_supported_quote(item.verbatim_quote, passage_text):
            rejection = "VERBATIM_QUOTE_NOT_SUPPORTED_BY_PASSAGE"

        if rejection:
            warnings.append(f"EVIDENCE_REJECTED[{index}]:{rejection}:{item.evidence_id}")
            continue

        updates: dict[str, str] = {}
        if not item.source_locator.strip():
            updates["source_locator"] = source_locator
        if not item.source_pmid:
            updates["source_pmid"] = bundle.source_pmid
        if updates:
            item = item.model_copy(update=updates)
        accepted_evidence.append(item)

    accepted_cases: list[CaseFamilyRecord] = []
    for index, case in enumerate(bundle.cases):
        if not case.case_uid.strip():
            warnings.append(f"CASE_REJECTED[{index}]:MISSING_CASE_UID")
        elif not case.source_pmid or not case.source_pmid.strip():
            warnings.append(f"CASE_REJECTED[{index}]:MISSING_SOURCE_PMID:{case.case_uid}")
        elif case.source_pmid != bundle.source_pmid:
            warnings.append(f"CASE_REJECTED[{index}]:SOURCE_PMID_MISMATCH:{case.case_uid}")
        elif target_allele_key not in case.allele_keys:
            warnings.append(f"CASE_REJECTED[{index}]:TARGET_ALLELE_NOT_LISTED:{case.case_uid}")
        elif case.source_locator.strip() and case.source_locator.strip() != source_locator.strip():
            warnings.append(f"CASE_REJECTED[{index}]:SOURCE_LOCATOR_MISMATCH:{case.case_uid}")
        else:
            if not case.source_locator.strip():
                case = case.model_copy(update={"source_locator": source_locator})
            accepted_cases.append(case)

    return (
        bundle.model_copy(update={"evidence_items": accepted_evidence, "cases": accepted_cases}),
        warnings,
    )


def _contains_2b_subtype_label(value: str | None) -> bool:
    if not value:
        return False
    normalized = value.replace("_", " ").replace("-", " ")
    return bool(
        re.search(
            r"\b(?:type\s*2b|vwd\s*2b|von\s+willebrand(?:\s+disease)?\s+2b)\b",
            normalized,
            flags=re.IGNORECASE,
        )
    )


def _case_has_2b_specificity(case: CaseFamilyRecord, passage_text: str) -> bool:
    """Require extracted case data and its passage to support a VWD 2B feature."""
    if _contains_2b_subtype_label(case.author_final_subtype) or _contains_2b_subtype_label(
        case.lab_phenotype
    ):
        if _contains_2b_subtype_label(passage_text):
            return True

    passage_has_ripa = bool(
        re.search(
            r"\b(?:ripa|ldipa|hdipa|ld[-\s]?ripa|hd[-\s]?ripa|"
            r"ristocetin(?:[-\s]+induced)?[-\s]+platelet(?:[-\s]+agglutination)?)\b",
            passage_text,
            flags=re.IGNORECASE,
        )
    )
    if passage_has_ripa:
        for lab in case.labs:
            lab_text = " ".join(
                part for part in (lab.assay_name, lab.method, lab.text_value) if part
            )
            if lab.status == "OBSERVED" and re.search(
                r"\b(?:ripa|ldipa|hdipa|ristocetin)\b", lab_text, flags=re.IGNORECASE
            ):
                return True

    passage_has_multimer = bool(re.search(r"\bmultimers?\b", passage_text, re.IGNORECASE))
    if passage_has_multimer:
        for lab in case.labs:
            lab_text = " ".join(
                part for part in (lab.assay_name, lab.method, lab.text_value) if part
            )
            if lab.status == "OBSERVED" and re.search(r"\bmultimers?\b", lab_text, re.IGNORECASE):
                return True
        for result in case.multimer_results:
            if result.status == "OBSERVED" and (
                result.hmwm_status != "MISSING" or bool(result.raw_text)
            ):
                return True

    return False


def prepare_bundle_for_06a(
    bundle: ExtractionBundle,
    *,
    pmcid: str,
    disease_subtype: str,
    passage_text: str,
) -> tuple[ExtractionBundle, list[EvidenceItem], list[EvidenceItem]]:
    """Normalize paper identity, PP4 deduplication, and VWD 2B PP4 eligibility.

    The returned bundle retains held PP4 items for audit. Only scoreable evidence
    should be passed into the deterministic 06A engine.
    """
    normalized_cases: list[CaseFamilyRecord] = []
    for case in bundle.cases:
        suffix = case.case_uid.strip()
        prefixes = [
            f"PMID{bundle.source_pmid}_",
            f"PMID_{bundle.source_pmid}_",
            f"{bundle.source_pmid}_",
            f"PMCID:{pmcid}_",
            f"{pmcid}_",
        ]
        changed = True
        while changed:
            changed = False
            for prefix in prefixes:
                if suffix.casefold().startswith(prefix.casefold()):
                    suffix = suffix[len(prefix):]
                    changed = True
        suffix = suffix.strip(" _") or f"CASE_{sha256_bytes(case.source_locator.encode())[:12]}"
        normalized_cases.append(
            case.model_copy(
                update={
                    "case_uid": f"{pmcid}_{suffix}",
                    "cohort_id": pmcid,
                }
            )
        )

    normalized_evidence: list[EvidenceItem] = []
    scoreable_items: list[EvidenceItem] = []
    held_pp4_items: list[EvidenceItem] = []
    requires_2b_specificity = disease_subtype == "VWD_2B"

    for item in bundle.evidence_items:
        updates: dict[str, Any] = {"adopted": None, "exclusion_reason": None}
        if item.code.strip().upper() == "PP4":
            updates["dedup_entity_key"] = f"{item.allele_key}|PP4"
        normalized_item = item.model_copy(update=updates)

        if requires_2b_specificity and normalized_item.code.strip().upper() == "PP4":
            supporting_cases = [
                case
                for case in normalized_cases
                if case.source_locator == normalized_item.source_locator
                and normalized_item.allele_key in case.allele_keys
            ]
            if not any(_case_has_2b_specificity(case, passage_text) for case in supporting_cases):
                normalized_item = normalized_item.model_copy(
                    update={
                        "adopted": False,
                        "exclusion_reason": "PP4_REQUIRES_VWD_2B_SPECIFIC_PHENOTYPE_EVIDENCE",
                    }
                )
                held_pp4_items.append(normalized_item)
            else:
                scoreable_items.append(normalized_item)
        else:
            scoreable_items.append(normalized_item)
        normalized_evidence.append(normalized_item)

    normalized_bundle = bundle.model_copy(
        update={
            "evidence_items": normalized_evidence,
            "cases": normalized_cases,
        }
    )
    return normalized_bundle, scoreable_items, held_pp4_items


def deduplicate_cases(cases: list[CaseFamilyRecord]) -> list[CaseFamilyRecord]:
    """Deduplicate repeated sightings of the same case across sub-tables/papers.

    Example (UC-10): BRNO-VWD Appendix A Family 38 Case 83 appears in both
    Type 1 family context and Type 3 sub-table (marked with £). We merge the
    duplicate rows for the same `case_uid` while retaining all source locators,
    and keep distinct patients (Cases 81, 82, 83) strictly separate.
    """
    merged: dict[str, CaseFamilyRecord] = {}
    for case in cases:
        if case.case_uid not in merged:
            merged[case.case_uid] = case.model_copy(deep=True)
            continue
        existing = merged[case.case_uid]
        locators = list(
            dict.fromkeys(
                [existing.source_locator, *existing.merged_duplicate_locators, case.source_locator]
            )
        )
        # Prefer richer labs / multimer / final subtype without overwriting non-empty fields
        new_labs = list(existing.labs)
        existing_assays = {(l.assay_name, l.status) for l in new_labs}
        for lab in case.labs:
            if (lab.assay_name, lab.status) not in existing_assays:
                new_labs.append(lab)
        new_mm = list(existing.multimer_results)
        existing_mm = {m.assay_method for m in new_mm}
        for mm in case.multimer_results:
            if mm.assay_method not in existing_mm:
                new_mm.append(mm)

        merged[case.case_uid] = existing.model_copy(
            update={
                "labs": new_labs,
                "multimer_results": new_mm,
                "merged_duplicate_locators": [loc for loc in locators if loc != existing.source_locator],
                "cross_paper_overlap_ids": list(
                    dict.fromkeys([*existing.cross_paper_overlap_ids, *case.cross_paper_overlap_ids])
                ),
                "lab_phenotype": existing.lab_phenotype or case.lab_phenotype,
                "author_final_subtype": existing.author_final_subtype or case.author_final_subtype,
            }
        )
    return list(merged.values())


def extract_from_text_with_llm(
    *,
    call_key: str,
    source_pmid: str,
    allele_key: str,
    passage_text: str,
    source_locator: str = "",
    route: GatewayRouteSpec | None = None,
    execute: bool = False,
    max_retries: int = 1,
    receipt_sink: list[TechnicalCallReceipt] | None = None,
) -> tuple[ExtractionBundle | None, TechnicalCallReceipt]:
    """Extract structured candidate evidence/cases from literature text.

    In default (`execute=False`) mode, returns `(None, DRY_RUN receipt)` without
    making any network request.
    """
    if max_retries < 0:
        raise ValueError("max_retries must be zero or greater")
    repair_limit = min(max_retries, 1)
    schema_text = json.dumps(ExtractionBundle.model_json_schema(), ensure_ascii=False, indent=2)
    system_prompt = (
        "You are a precision biomedical evidence extractor for VWF/VWD. Extract only "
        "primary patient/family observations and primary functional, segregation, or "
        "case-level observations explicitly stated in the supplied passage. For each "
        "CaseFamilyRecord preserve exact laboratory values and units, ratios, multimer "
        "results, zygosity, and phase when present. Candidate EvidenceItem codes may "
        "include PS3, PS4, PP1, PP4, PM3, and BS4 when the passage supports them. "
        "Never emit BA1, BS1, PM2, PM2_Supporting, PP3, BP4, or DATABASE_LABEL. "
        "Never calculate ACMG/ClinGen classifications, Tavtigian points, or VWD subtype "
        "thresholds. Copy each verbatim_quote exactly from passage_text, and copy the "
        "exact source_locator supplied with the passage. Return one JSON object matching "
        "this exact Pydantic schema, with no extra keys:\n"
        f"{schema_text}"
    )
    base_payload: dict[str, Any] = {
        "source_pmid": source_pmid,
        "target_allele_key": allele_key,
        "source_locator": source_locator,
        "passage_text": passage_text,
    }
    user_payload = json.dumps(base_payload, ensure_ascii=False)
    req_hash = sha256_bytes((system_prompt + "\n" + user_payload).encode("utf-8"))
    model_name = route.model_name if route else "deterministic-dry-run"

    def emit(receipt: TechnicalCallReceipt) -> None:
        if receipt_sink is not None:
            receipt_sink.append(receipt)

    if not execute:
        receipt = TechnicalCallReceipt(
            call_key=call_key,
            stage="EXTRACT_STRUCTURED_EVIDENCE",
            status="DRY_RUN",
            requested_model=model_name,
            request_sha256=req_hash,
        )
        emit(receipt)
        return None, receipt

    if route is None:
        receipt = TechnicalCallReceipt(
            call_key=call_key,
            stage="EXTRACT_STRUCTURED_EVIDENCE",
            status="TECHNICAL_UNSCORED",
            requested_model=model_name,
            request_sha256=req_hash,
            error_code="MISSING_GATEWAY_ROUTE",
            error_message="Live execution was requested without a GatewayRouteSpec.",
        )
        emit(receipt)
        return None, receipt

    if "dashscope" in route.base_url.lower():
        raise ValueError("POLICY_VIOLATION: DashScope endpoint is prohibited; use configured gateway.")

    api_key = os.environ.get(route.api_key_env)
    if not api_key:
        receipt = TechnicalCallReceipt(
            call_key=call_key,
            stage="EXTRACT_STRUCTURED_EVIDENCE",
            status="TECHNICAL_UNSCORED",
            requested_model=route.model_name,
            request_sha256=req_hash,
            error_code="MISSING_API_KEY_ENV",
            error_message=f"Environment variable {route.api_key_env} is not set.",
        )
        emit(receipt)
        return None, receipt

    t0 = time.monotonic()
    active_call_key = call_key
    active_request_hash = req_hash
    try:
        from openai import OpenAI  # type: ignore[import-not-found]

        client = OpenAI(
            api_key=api_key,
            base_url=route.base_url,
            timeout=route.timeout_seconds,
            max_retries=0,
        )
        repair_error: str | None = None
        for attempt in range(repair_limit + 1):
            attempt_key = call_key if attempt == 0 else f"{call_key}:repair1"
            active_call_key = attempt_key
            attempt_payload = dict(base_payload)
            if repair_error is not None:
                attempt_payload["invalid_response"] = raw_content
                attempt_payload["validation_error"] = repair_error
            attempt_user_payload = json.dumps(attempt_payload, ensure_ascii=False)
            attempt_hash = sha256_bytes(
                (system_prompt + "\n" + attempt_user_payload).encode("utf-8")
            )
            active_request_hash = attempt_hash
            request_options: dict[str, Any] = {}
            if route.model_name.lower().startswith("deepseek-v4"):
                request_options["extra_body"] = {"thinking": {"type": "disabled"}}
            resp = client.chat.completions.create(
                model=route.model_name,
                temperature=route.temperature,
                max_tokens=route.max_tokens,
                response_format={"type": "json_object"},
                messages=[
                    {"role": "system", "content": system_prompt},
                    {"role": "user", "content": attempt_user_payload},
                ],
                **request_options,
            )
            choice = resp.choices[0]
            raw_content = choice.message.content or ""
            resp_hash = sha256_bytes(raw_content.encode("utf-8"))
            elapsed = round(time.monotonic() - t0, 3)
            usage = getattr(resp, "usage", None)
            usage_details = getattr(usage, "completion_tokens_details", None)
            prompt_tokens = getattr(usage, "prompt_tokens", None)
            completion_tokens = getattr(usage, "completion_tokens", None)
            reasoning_tokens = getattr(usage_details, "reasoning_tokens", None)
            if reasoning_tokens is None:
                reasoning_tokens = getattr(usage, "reasoning_tokens", None)
            try:
                bundle = ExtractionBundle.model_validate_json(raw_content)
            except ValidationError as ve:
                repair_error = str(ve)
                receipt = TechnicalCallReceipt(
                    call_key=attempt_key,
                    stage="EXTRACT_STRUCTURED_EVIDENCE",
                    status="SCHEMA_REJECTED",
                    requested_model=route.model_name,
                    reported_model=getattr(resp, "model", None),
                    request_sha256=attempt_hash,
                    response_sha256=resp_hash,
                    finish_reason=choice.finish_reason,
                    prompt_tokens=prompt_tokens,
                    completion_tokens=completion_tokens,
                    reasoning_tokens=reasoning_tokens,
                    error_code="PYDANTIC_VALIDATION_ERROR",
                    error_message=repair_error[:500],
                    elapsed_seconds=elapsed,
                )
                emit(receipt)
                if attempt >= repair_limit:
                    return None, receipt
                continue

            receipt = TechnicalCallReceipt(
                call_key=attempt_key,
                stage="EXTRACT_STRUCTURED_EVIDENCE",
                status="COMPLETE",
                requested_model=route.model_name,
                reported_model=getattr(resp, "model", None),
                request_sha256=attempt_hash,
                response_sha256=resp_hash,
                finish_reason=choice.finish_reason,
                prompt_tokens=prompt_tokens,
                completion_tokens=completion_tokens,
                reasoning_tokens=reasoning_tokens,
                elapsed_seconds=elapsed,
            )
            emit(receipt)
            return bundle, receipt

        raise RuntimeError("LLM extraction retry loop ended without a response")
    except Exception as exc:  # noqa: BLE001
        quota_error_code = _quota_failure_code(exc)
        receipt = TechnicalCallReceipt(
            call_key=active_call_key,
            stage="EXTRACT_STRUCTURED_EVIDENCE",
            status="QUOTA_BLOCKED" if quota_error_code else "TECHNICAL_UNSCORED",
            requested_model=route.model_name,
            request_sha256=active_request_hash,
            error_code=quota_error_code or type(exc).__name__,
            error_message=redact_secret_values(str(exc))[:500],
            elapsed_seconds=round(time.monotonic() - t0, 3),
        )
        emit(receipt)
        return None, receipt
