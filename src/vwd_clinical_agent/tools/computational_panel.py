from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import json
import os
import re
from typing import Any

import pandas as pd

from ..schemas import EvidenceItem, VariantContext, utc_now


AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}


def compact_missense(hgvs_p: str | None) -> str | None:
    if not hgvs_p:
        return None
    text = hgvs_p.strip()
    three_letter = "|".join(AA3_TO_1)
    one_letter = "".join(AA3_TO_1.values())
    match = re.fullmatch(
        rf"p\.({three_letter}|[{one_letter}])(\d+)({three_letter}|[{one_letter}])",
        text,
    )
    if not match:
        return None
    ref, position, alt = match.groups()
    ref_one = AA3_TO_1.get(ref, ref)
    alt_one = AA3_TO_1.get(alt, alt)
    return f"{ref_one}{position}{alt_one}"


def add_direction_neutral_md_deltas(payload: dict[str, Any]) -> dict[str, Any]:
    """Expose arithmetic case-minus-WT values already implicit in a payload.

    This is a lossless FHIR-preparation step, not a biological interpretation.
    It lets the Agent inspect matched values without doing hidden arithmetic and
    also upgrades frozen evidence generated before every MD layer stored deltas.
    """

    enriched = deepcopy(payload)
    for measurement in enriched.get("measurements", []):
        if not isinstance(measurement, dict) or not str(measurement.get("code", "")).startswith("md."):
            continue
        case_values = measurement.get("case_value")
        reference = measurement.get("matched_reference")
        reference_values = reference.get("values") if isinstance(reference, dict) else None
        if not isinstance(case_values, dict) or not isinstance(reference_values, dict):
            continue
        values = {
            key: float(case_values[key]) - float(reference_values[key])
            for key in case_values.keys() & reference_values.keys()
            if isinstance(case_values[key], (int, float))
            and not isinstance(case_values[key], bool)
            and isinstance(reference_values[key], (int, float))
            and not isinstance(reference_values[key], bool)
        }
        if values:
            measurement["derived_case_minus_matched_reference"] = {
                "definition": "case value minus matched-reference value for the same named metric",
                "values": values,
                "biological_direction_assigned": False,
            }
    return enriched


def current_computational_conclusion(
    source: str, payload: dict[str, Any], stored_conclusion: Any
) -> str:
    """Replace stale MD layer counts while preserving all other source prose."""

    if source not in {"md_type1_panel", "md_targeted_panel"} or not payload:
        return str(stored_conclusion or "Returned computational result available.")
    measurements = [item for item in payload.get("measurements", []) if isinstance(item, dict)]
    unusable_statuses = {"complete_no_go", "unavailable", "not_returned", "failed_qc"}
    usable = [item for item in measurements if item.get("status") not in unusable_statuses]
    excluded = list(payload.get("excluded_layers", [])) + [
        item for item in measurements if item not in usable
    ]
    return (
        f"Targeted equilibrium MD contains {len(usable)} usable case-local measurement layer(s) "
        f"for {payload.get('variant', 'the queried variant')}; {len(excluded)} layer(s) are "
        "unavailable or excluded. Matched WT values are included wherever the source artifact provides them."
    )


class LocalComputationalPanelProvider:
    """Read-only adapter for already-computed AlphaGenome and Boltz/mechanism panels.

    The provider never launches AlphaGenome or Boltz. Missing rows remain explicit
    pending requests and are not converted into negative evidence.
    """

    name = "local_computational_panels"
    version = "v2-paired-md"

    def __init__(self, repo_root: str | Path):
        self.repo_root = Path(repo_root)
        self.ag_path = self.repo_root / "results/07_VCF_AlphaGenome_Results.csv"
        self.ag = pd.read_csv(self.ag_path) if self.ag_path.exists() else pd.DataFrame()
        override = os.environ.get("VWF_COMPUTATIONAL_EVIDENCE", "").strip()
        canonical = (
            self.repo_root
            / "outputs/computational_evidence_16case_20260905/agent_ready/evidence.csv"
        )
        defaults = [canonical] if canonical.exists() else [
            self.repo_root / "outputs/type1_panel_agent_20260828/server_results/type1_computational_evidence.csv",
            self.repo_root / "outputs/type2b_panel_agent_20260829/server_results/type2b_computational_evidence.csv",
        ]
        self.returned_paths = [Path(override)] if override else defaults
        returned_frames = [pd.read_csv(path) for path in self.returned_paths if path.exists()]
        self.returned = pd.concat(returned_frames, ignore_index=True, sort=False) if returned_frames else pd.DataFrame()
        priority_paths = [
            self.repo_root / "outputs/type1_panel_agent_20260828/server_bundle/md_priority.csv",
            self.repo_root / "outputs/type2b_panel_agent_20260829/server_bundle/md_priority.csv",
        ]
        priority_frames = [pd.read_csv(path) for path in priority_paths if path.exists()]
        self.md_priority = pd.concat(priority_frames, ignore_index=True, sort=False) if priority_frames else pd.DataFrame()
        self.mechanism_tool: Any | None = None
        mechanism_path = self.repo_root / "output/eval_v2_with_type2m_lof_hf/eval_v2_predictions.csv"
        self.mechanism_predictions = (
            pd.read_csv(mechanism_path)[
                ["aa_change", "pred_with_md", "confidence_with_md", "reasoning_with_md"]
            ]
            if mechanism_path.exists()
            else pd.DataFrame()
        )

    def collect(
        self,
        *,
        patient_id: str,
        variant: VariantContext,
        lookup_patient_id: str | None = None,
    ) -> tuple[list[EvidenceItem], dict[str, Any]]:
        """Return label-masked evidence for a public case identifier.

        ``lookup_patient_id`` and ``variant.source_lookup_id`` are internal join
        keys only. Neither is copied into an EvidenceItem or FHIR resource.
        """
        items: list[EvidenceItem] = []
        lookup_patient_id = lookup_patient_id or patient_id
        statuses: dict[str, Any] = {
            "variant_id": variant.source_row_id,
            "alphagenome": "not_applicable",
            "boltz": "not_applicable",
            "md": "not_applicable",
        }
        if variant.gene.upper() != "VWF":
            statuses["reason"] = f"gene={variant.gene}; VWF panels not applicable"
            return items, statuses

        returned_items = self._returned_items(patient_id, lookup_patient_id, variant)
        items.extend(returned_items)
        returned_ag = any(item.source == "alphagenome_full_profile" for item in returned_items)
        returned_boltz = any(
            item.source in {"boltz2_type1_panel", "boltz2_functional_panel", "boltz_mechanism_classifier"}
            for item in returned_items
        )
        returned_md = any(item.source in {"md_type1_panel", "md_targeted_panel"} for item in returned_items)

        ag_item = None if returned_ag else self._alphagenome_item(patient_id, variant)
        if returned_ag:
            statuses["alphagenome"] = "returned_full_profile_embedded"
        elif ag_item is not None:
            items.append(ag_item)
            statuses["alphagenome"] = "existing_result_matched"
        elif variant.alphagenome_request_status == "READY":
            statuses["alphagenome"] = "request_pending"
        else:
            statuses["alphagenome"] = variant.alphagenome_request_status or "not_modelable"

        compact = compact_missense(variant.hgvs_p)
        mechanism_item = None if returned_boltz else self._mechanism_item(patient_id, variant, compact)
        if returned_boltz:
            statuses["boltz"] = "returned_panel_embedded"
        elif mechanism_item is not None:
            items.append(mechanism_item)
            statuses["boltz"] = "existing_result_interpreted"
        elif variant.boltz_request_status == "READY":
            statuses["boltz"] = "request_pending"
        else:
            statuses["boltz"] = variant.boltz_request_status or "not_modelable"
        if returned_md:
            statuses["md"] = "returned_panel_embedded"
        else:
            statuses["md"] = self._md_status(lookup_patient_id, variant, compact)
        return items, statuses

    def _md_status(self, patient_id: str, variant: VariantContext, compact: str | None) -> str:
        if variant.boltz_request_status != "READY" or compact is None:
            return "not_modelable"
        if self.md_priority.empty:
            return "not_targeted_by_panel_design"
        case_match = (
            self.md_priority.get("case_id", pd.Series(dtype="object"))
            .fillna("")
            .astype(str)
            .eq(patient_id)
            .any()
        )
        change_match = (
            self.md_priority.get("aa_change", pd.Series(dtype="object"))
            .fillna("")
            .astype(str)
            .str.removeprefix("VWF_")
            .eq(compact)
            .any()
        )
        if case_match or change_match:
            return "targeted_result_missing"
        return "not_targeted_by_panel_design"

    def _returned_items(
        self,
        patient_id: str,
        lookup_patient_id: str,
        variant: VariantContext,
    ) -> list[EvidenceItem]:
        if self.returned.empty or "case_id" not in self.returned.columns:
            return []
        matches = self.returned[self.returned["case_id"].astype(str).eq(lookup_patient_id)]
        if len(matches) > 1:
            compact = compact_missense(variant.hgvs_p)
            coordinate = (
                f"{variant.hg38_chromosome}:{variant.hg38_position}:{variant.hg38_ref}>{variant.hg38_alt}"
                if all((variant.hg38_chromosome, variant.hg38_position, variant.hg38_ref, variant.hg38_alt))
                else ""
            )
            tokens = {
                value
                for value in (
                    variant.source_lookup_id,
                    variant.hgvs_c,
                    variant.hgvs_p,
                    compact,
                    coordinate,
                )
                if value
            }
            specific = matches[
                matches.apply(
                    lambda row: any(
                        token in str(row.get("source_record_id", ""))
                        or token == str(row.get("query", ""))
                        for token in tokens
                    ),
                    axis=1,
                )
            ]
            if not specific.empty:
                matches = specific
        items: list[EvidenceItem] = []
        for index, row in matches.iterrows():
            source = str(row.get("source", "")).strip()
            if not source:
                continue
            payload = add_direction_neutral_md_deltas(_dict_value(row.get("computational_payload")))
            items.append(
                EvidenceItem(
                    source=source,
                    source_record_id=f"{patient_id}:variant-{variant.variant_index}:{source}:{index}",
                    query=str(variant.hgvs_c or variant.hgvs_p or variant.source_row_id),
                    retrieved_at=str(row.get("retrieved_at") or utc_now()),
                    source_version=str(row.get("source_version") or "returned-computational-evidence"),
                    supports=_list_value(row.get("supports")),
                    refutes=_list_value(row.get("refutes")),
                    conclusion=current_computational_conclusion(
                        source, payload, row.get("conclusion")
                    ),
                    confidence=_float(row.get("confidence")),
                    evidence_level="mechanism_model",
                    limitations=_list_value(row.get("limitations")),
                    raw_excerpt_locator=f"local://computational-evidence/{source}",
                    computational_payload=payload,
                )
            )
        return items

    def _alphagenome_item(self, patient_id: str, variant: VariantContext) -> EvidenceItem | None:
        if self.ag.empty or not all((variant.hg38_chromosome, variant.hg38_position, variant.hg38_ref, variant.hg38_alt)):
            return None
        matches = self.ag[
            self.ag["hg38_chr"].astype(str).eq(str(variant.hg38_chromosome))
            & pd.to_numeric(self.ag["hg38_pos"], errors="coerce").eq(int(variant.hg38_position))
            & self.ag["ref"].astype(str).str.upper().eq(str(variant.hg38_ref).upper())
            & self.ag["alt"].astype(str).str.upper().eq(str(variant.hg38_alt).upper())
            & self.ag["Status"].astype(str).str.casefold().eq("success")
        ]
        if matches.empty:
            return None
        row = matches.iloc[0]
        rna = _float(row.get("AG_RNA_SEQ"))
        splice = _float(row.get("AG_SPLICE_SITES"))
        delta = _float(row.get("Delta_Max_Core"))
        supports = ["splice_effect_candidate"] if splice is not None and splice >= 0.5 else []
        return EvidenceItem(
            source="alphagenome_existing_panel",
            source_record_id=f"{patient_id}:{variant.variant_index}:alphagenome",
            query=f"{variant.hg38_chromosome}:{variant.hg38_position}:{variant.hg38_ref}>{variant.hg38_alt}",
            retrieved_at=utc_now(),
            source_version=self.ag_path.name,
            supports=supports,
            conclusion=f"Existing unsigned AlphaGenome maxima: RNA={rna}, splice-sites={splice}, core={delta}.",
            confidence=None,
            evidence_level="mechanism_model",
            limitations=[
                "These are absolute maximum deltas, not signed gene-level expression effects.",
                "A large score is a prioritization signal and is not a pathogenicity or subtype diagnosis.",
            ],
            raw_excerpt_locator=str(self.ag_path),
        )

    def _mechanism_item(
        self,
        patient_id: str,
        variant: VariantContext,
        compact: str | None,
    ) -> EvidenceItem | None:
        if compact is None or self.mechanism_predictions.empty:
            return None
        matches = self.mechanism_predictions[self.mechanism_predictions["aa_change"].astype(str).eq(compact)]
        if matches.empty:
            return None
        row = matches.iloc[0]
        predicted = str(row.get("pred_with_md", "uncertain"))
        confidence = _float(row.get("confidence_with_md"))
        reasoning = str(row.get("reasoning_with_md", ""))
        supports = [] if predicted == "uncertain" else [predicted]
        return EvidenceItem(
            source="boltz_mechanism_classifier",
            source_record_id=f"{patient_id}:{variant.variant_index}:boltz-mechanism",
            query=compact,
            retrieved_at=utc_now(),
            source_version="agentic_vwf_classifier+boltz2_vwd_functional_panel",
            supports=supports,
            conclusion=f"Prior AgenticVWFClassifier prediction: {predicted}" + (f"; {reasoning}" if reasoning else ""),
            confidence=confidence,
            evidence_level="mechanism_model",
            limitations=[
                "Research-only mechanism evidence; it cannot establish clinical pathogenicity.",
                "Boltz/AF3 confidence metrics are structural proxies and require assay or clinical confirmation.",
            ],
            raw_excerpt_locator="output/boltz2_vwd_functional_panel/evidence_matrix.csv",
        )


def _float(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if pd.notna(number) else None


def _list_value(value: Any) -> list[str]:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return []
    text = str(value).strip()
    if not text:
        return []
    if text.startswith("["):
        try:
            parsed = json.loads(text)
            if isinstance(parsed, list):
                return [str(item) for item in parsed if str(item).strip()]
        except json.JSONDecodeError:
            pass
    return [item.strip() for item in text.split("|") if item.strip()]


def _dict_value(value: Any) -> dict[str, Any]:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return {}
    if isinstance(value, dict):
        return value
    text = str(value).strip()
    if not text:
        return {}
    try:
        parsed = json.loads(text)
    except json.JSONDecodeError:
        return {}
    return parsed if isinstance(parsed, dict) else {}
