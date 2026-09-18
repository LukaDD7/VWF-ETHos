"""Direction-neutral checks of report contracts, not an automated clinical verdict."""
from __future__ import annotations

import json
import math
import re
from typing import Any

from .schemas import MechanismReasoningOutput


def _value_is_source_subset(candidate: Any, source: Any) -> bool:
    if isinstance(candidate, dict):
        return isinstance(source, dict) and bool(candidate) and all(
            key in source and _value_is_source_subset(value, source[key])
            for key, value in candidate.items()
        )
    if isinstance(candidate, list):
        return isinstance(source, list) and candidate == source
    if isinstance(candidate, (int, float)) and not isinstance(candidate, bool):
        return (
            isinstance(source, (int, float))
            and not isinstance(source, bool)
            and math.isclose(float(candidate), float(source), rel_tol=1e-7, abs_tol=1e-9)
        )
    return candidate == source


def check_evidence_contract(result: MechanismReasoningOutput, evidence: list[dict[str, Any]]) -> list[dict[str, str]]:
    issues = []
    resources = {item["resource_id"]: item for item in evidence}
    if re.search(r"\[derived_metrics(?:\.[^\]]*)?\]", result.report_markdown):
        issues.append({"code": "derived_metric_requires_source_observation_citations", "evidence_ref": ""})
    if len(result.report_markdown.split()) > 900:
        issues.append({"code": "report_over_900_words", "evidence_ref": ""})
    computational = {ref for ref, item in resources.items() if item.get("measurements")}
    assessed = {item.evidence_ref for item in result.computational_assessments}
    for ref in sorted(computational - assessed):
        issues.append({"code": "computational_not_assessed", "evidence_ref": ref})
    for assessment in result.computational_assessments:
        measurements = resources.get(assessment.evidence_ref, {}).get("measurements", [])
        measurement_codes = [str(item.get("code")) for item in measurements if item.get("code")]
        observed_text = str(assessment.observed_result)
        comparison_text = str(assessment.reference_comparison)
        mechanism_text = str(assessment.mechanism_interpretation)
        generic_placeholder = any(
            phrase in mechanism_text.casefold()
            for phrase in (
                "retained as descriptive mechanism context",
                "does not convert it into a subtype claim",
                "supplied model output is retained",
            )
        )
        if generic_placeholder:
            issues.append({"code": "computational_generic_placeholder", "evidence_ref": assessment.evidence_ref})
        if measurement_codes and not any(code in observed_text for code in measurement_codes):
            issues.append({
                "code": "computational_observed_result_missing_measurement_code",
                "evidence_ref": assessment.evidence_ref,
            })
        has_numeric_matched_reference = any(
            isinstance(item.get("matched_reference"), dict)
            and isinstance(item["matched_reference"].get("values"), (dict, int, float))
            for item in measurements
        )
        if has_numeric_matched_reference and not re.search(r"[-+]?\d", observed_text + " " + comparison_text):
            issues.append({
                "code": "computational_case_reference_values_missing",
                "evidence_ref": assessment.evidence_ref,
            })
        if len(mechanism_text.split()) < 12:
            issues.append({"code": "computational_mechanism_too_thin", "evidence_ref": assessment.evidence_ref})
        # Contract explicitly labels these readouts as confidence proxies. Never infer clinical direction.
        is_boltz = measurements and all(str(m.get("code", "")).startswith(("boltz.", "boltz2."))
            and m.get("primary_metric") in {"iptm", "ptm", "ptm_or_plddt", "plddt"} for m in measurements)
        if is_boltz and assessment.signal_assessment != "context_only":
            issues.append({"code": "confidence_proxy_used_as_function", "evidence_ref": assessment.evidence_ref})
    if not result.evidence_checks:
        issues.append({"code": "evidence_checks_missing", "evidence_ref": ""})
    checked_refs = {str(check.get("evidence_ref", "")) for check in result.evidence_checks}
    for ref in sorted(computational - checked_refs):
        issues.append({"code": "computational_evidence_check_missing", "evidence_ref": ref})
    for ref in computational:
        by_code = {m.get("code"): m for m in resources[ref]["measurements"]}
        modalities = {m.get("modality", m.get("output_type")) for m in resources[ref]["measurements"]
                      if m.get("code", "").startswith(("alphagenome.raw_", "alphagenome.paired_"))
                      and m.get("status") in {"success", "available"}}
        assessments = [m.model_dump(mode="json") if hasattr(m, "model_dump") else m
                       for m in getattr(result, "modality_assessments", [])]
        assessments = [m for m in assessments if m.get("evidence_ref") == ref]
        # A display label may include explanatory parentheses. Resolve the exact
        # measurement code to source metadata instead of fuzzy matching prose.
        reviewed = set()
        paired_reviewed = set()
        assessments_by_modality: dict[str, list[dict[str, Any]]] = {}
        for assessment in assessments:
            measurement_codes = assessment.get("measurement_codes")
            if measurement_codes is None and assessment.get("measurement_code"):
                measurement_codes = [assessment["measurement_code"]]  # archived pre-v3 output
            measurement_codes = [str(code) for code in (measurement_codes or [])]
            if not measurement_codes and assessment.get("status") not in {"unavailable", "not_returned", "failed_qc"}:
                issues.append({"code": "alphagenome_assessment_missing_measurement_code", "evidence_ref": ref})
            known_sources = [by_code[code] for code in measurement_codes if code in by_code]
            for code in sorted(set(measurement_codes) - set(by_code)):
                issues.append({"code": "alphagenome_assessment_unknown_measurement_code:" + code, "evidence_ref": ref})
            source_modalities = {
                source.get("modality", source.get("output_type")) for source in known_sources
            }
            modality = next(iter(source_modalities - {None}), assessment.get("modality"))
            reviewed.add(modality)
            if modality is not None:
                assessments_by_modality.setdefault(str(modality), []).append(assessment)
            if any(str(source.get("code", "")).startswith("alphagenome.paired_") for source in known_sources):
                paired_reviewed.add(modality)
                if assessment.get("paired_measurement_disposition") not in {None, "selected"}:
                    issues.append({"code": "alphagenome_paired_disposition_inconsistent", "evidence_ref": ref})
                for source in known_sources:
                    if not str(source.get("code", "")).startswith("alphagenome.paired_"):
                        continue
                    required = ("ref_value", "alt_value", "delta_value")
                    if any(assessment.get(field) is None for field in required):
                        issues.append({"code": "alphagenome_paired_values_missing", "evidence_ref": ref})
                    if not assessment.get("track_or_biosample"):
                        issues.append({"code": "alphagenome_paired_track_missing", "evidence_ref": ref})
                    elif not all(
                        str(label).casefold() in json.dumps(source, ensure_ascii=False).casefold()
                        for label in assessment.get("track_or_biosample", [])
                    ):
                        issues.append({"code": "alphagenome_paired_track_not_in_source", "evidence_ref": ref})
                    units = (source.get("official_output_definition") or {}).get("units")
                    if units and assessment.get("units") != units:
                        issues.append({"code": "alphagenome_paired_units_missing_or_mismatched", "evidence_ref": ref})
                    rv, av, dv = (assessment.get(field) for field in required)
                    if all(isinstance(value, (int, float)) and not isinstance(value, bool) for value in (rv, av, dv)):
                        candidates = []
                        for pair in source.get("track_pairs", []):
                            candidates.extend([
                                (pair.get("ref_at_peak"), pair.get("alt_at_peak"), pair.get("delta_at_peak")),
                                (pair.get("ref_mean"), pair.get("alt_mean"), pair.get("delta_mean")),
                            ])
                        if not any(
                            all(
                                isinstance(actual, (int, float))
                                and math.isclose(float(actual), float(expected), rel_tol=1e-7, abs_tol=1e-9)
                                for actual, expected in zip(candidate, (rv, av, dv))
                            )
                            for candidate in candidates
                        ):
                            issues.append({"code": "alphagenome_paired_values_not_same_source_track", "evidence_ref": ref})
        for modality in sorted(modalities - reviewed - {None}):
            issues.append({"code": "alphagenome_modality_not_assessed:" + modality, "evidence_ref": ref})
        paired_available = {m.get("modality", m.get("output_type")) for m in by_code.values()
                            if str(m.get("code", "")).startswith("alphagenome.paired_") and m.get("status") == "available"}
        for modality in sorted(paired_available - {None}):
            modality_assessments = assessments_by_modality.get(str(modality), [])
            if modality in paired_reviewed:
                continue
            explicitly_not_selected = any(
                item.get("paired_measurement_disposition") == "not_selected_scope_not_relevant"
                and bool(item.get("limitations"))
                for item in modality_assessments
            )
            if not explicitly_not_selected:
                issues.append({"code": "alphagenome_paired_measurement_disposition_missing:" + modality,
                               "evidence_ref": ref})
    md_codes = {
        (ref, m.get("code"))
        for ref, resource in resources.items()
        for m in resource.get("measurements", [])
        if str(m.get("code", "")).startswith("md.")
    }
    md_assessed = {
        (item.evidence_ref, item.measurement_code)
        for item in getattr(result, "md_layer_assessments", [])
    }
    for ref, code in sorted(md_codes - md_assessed):
        issues.append({"code": "md_layer_not_assessed:" + str(code), "evidence_ref": ref})
    for item in getattr(result, "md_layer_assessments", []):
        source = resources.get(item.evidence_ref, {})
        measurement = next((m for m in source.get("measurements", []) if m.get("code") == item.measurement_code), None)
        if measurement is None:
            issues.append({"code": "md_layer_unknown_measurement", "evidence_ref": item.evidence_ref})
            continue
        excluded = measurement.get("status") in {"complete_no_go", "unavailable", "not_returned", "failed_qc"}
        if excluded:
            if item.comparison_kind != "unavailable" or item.mechanism_contribution != "unavailable":
                issues.append({"code": "md_excluded_layer_used_as_evidence", "evidence_ref": item.evidence_ref})
            continue
        source_case = measurement.get("case_value")
        if item.case_value is None:
            issues.append({"code": "md_layer_missing_case_value", "evidence_ref": item.evidence_ref})
        elif not _value_is_source_subset(item.case_value, source_case):
            issues.append({"code": "md_layer_case_value_not_in_source", "evidence_ref": item.evidence_ref})
        matched = measurement.get("matched_reference") or {}
        source_reference = matched.get("values") if isinstance(matched, dict) else None
        if source_reference is not None:
            if item.comparison_kind != "case_vs_matched_wt":
                issues.append({"code": "md_matched_reference_not_used", "evidence_ref": item.evidence_ref})
            if item.reference_value is None:
                issues.append({"code": "md_layer_missing_reference_value", "evidence_ref": item.evidence_ref})
            elif not _value_is_source_subset(item.reference_value, source_reference):
                issues.append({"code": "md_layer_reference_value_not_in_source", "evidence_ref": item.evidence_ref})
            difference_source = (measurement.get("derived_case_minus_matched_reference") or {}).get("values")
            if item.observed_difference is None:
                issues.append({"code": "md_layer_missing_observed_difference", "evidence_ref": item.evidence_ref})
            elif difference_source is not None and not _value_is_source_subset(
                item.observed_difference, difference_source
            ):
                issues.append({"code": "md_layer_difference_not_in_source", "evidence_ref": item.evidence_ref})
        elif item.comparison_kind != "within_case_only":
            issues.append({"code": "md_layer_comparison_kind_inconsistent", "evidence_ref": item.evidence_ref})
    counter_refs = set(getattr(result, "contradicting_evidence_refs", []))
    for assessment in getattr(result, "subtype_assessments", []):
        counter_refs.update(assessment.counterevidence_refs)
    for ref in sorted(counter_refs):
        resource = resources.get(ref, {})
        if resource.get("type") == "Observation" and resource.get("value") == "not_available":
            issues.append({"code": "missing_observation_used_as_counterevidence", "evidence_ref": ref})
    for check in result.evidence_checks:
        ref = str(check.get("evidence_ref", ""))
        if ref not in resources:
            issues.append({"code": "check_unknown_reference", "evidence_ref": ref})
            continue
        quote = check.get("exact_excerpt")
        if ref in computational:
            for field in ("comparison_kind", "bridge_evidence_refs"):
                if field not in check:
                    issues.append({"code": "computational_check_missing_" + field, "evidence_ref": ref})
        if ref.startswith("DocumentReference/pubmed-"):
            for field in ("subject_variant", "experimental_system", "measured_outcome", "use_as"):
                if not check.get(field):
                    issues.append({"code": "literature_check_missing_" + field, "evidence_ref": ref})
            # A title is bibliographic metadata, not a supporting experimental passage.
            source = resources[ref]
            titles = [str(source.get("name") or ""), str(source.get("value") or "")]
            if quote and any(str(quote).strip() in title for title in titles):
                issues.append({"code": "literature_check_quotes_title_not_finding", "evidence_ref": ref})
            if not quote:
                issues.append({"code": "literature_check_missing_excerpt", "evidence_ref": ref})
        if quote:
            corpus = " ".join(json.dumps(resources[ref], ensure_ascii=False).split())
            needle = " ".join(json.dumps(str(quote), ensure_ascii=False)[1:-1].split())
            if needle not in corpus:
                issues.append({"code": "excerpt_not_in_supplied_resource", "evidence_ref": ref})
        for bridge in check.get("bridge_evidence_refs", []):
            if bridge not in resources:
                issues.append({"code": "bridge_unknown_reference", "evidence_ref": str(bridge)})
    return issues
