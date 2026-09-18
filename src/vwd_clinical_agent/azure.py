from __future__ import annotations

from dotenv import load_dotenv
import httpx
import json
import os
import time
from typing import Any, Protocol


class LLMProvider(Protocol):
    name: str
    version: str

    def complete_json(self, system_prompt: str, user_prompt: str) -> dict[str, Any]:
        """Return a validated JSON object."""


class DeterministicLLMProvider:
    name = "deterministic_policy"
    version = "v1-strict-stage3"

    @staticmethod
    def _compact(value: Any, limit: int = 500) -> str:
        rendered = json.dumps(value, ensure_ascii=False, sort_keys=True, default=str)
        return rendered if len(rendered) <= limit else rendered[: limit - 3] + "..."

    @staticmethod
    def _display_scalar(value: Any) -> str:
        if isinstance(value, float):
            return f"{value:.6g}"
        return str(value)

    @staticmethod
    def _representative_pair(measurement: dict[str, Any]) -> str:
        """Render one source-faithful case/reference/difference metric."""

        case_value = measurement.get("case_value")
        matched = measurement.get("matched_reference") or {}
        reference_value = matched.get("values") if isinstance(matched, dict) else None
        if not isinstance(case_value, dict):
            return f"case={DeterministicLLMProvider._compact(case_value, 120)}"
        preferred = (
            "primary_value",
            "variant_chain_backbone_rmsd_tail_mean_nm",
            "backbone_rmsd_tail_mean_nm",
            "AIM_all_contacts_tail40_50",
            "aim_a1_mindist_tail_nm",
            "mutation_site_ca_rmsf_nm",
            "mutation_local_heavy_contacts_tail_mean",
            "md_gpiba_contact_loss_abs",
            "backbone_rmsd_mean_nm",
        )
        key = next(
            (candidate for candidate in preferred if candidate in case_value),
            next(
                (
                    candidate
                    for candidate, value in case_value.items()
                    if isinstance(value, (int, float)) and not isinstance(value, bool)
                ),
                None,
            ),
        )
        if key is None:
            return f"case={DeterministicLLMProvider._compact(case_value, 120)}"
        text = f"case {key}={DeterministicLLMProvider._display_scalar(case_value[key])}"
        if isinstance(reference_value, dict) and key in reference_value:
            text += (
                f"; matched WT {key}="
                f"{DeterministicLLMProvider._display_scalar(reference_value[key])}"
            )
        difference = measurement.get("derived_case_minus_matched_reference") or {}
        difference_values = difference.get("values") if isinstance(difference, dict) else None
        if isinstance(difference_values, dict) and key in difference_values:
            text += (
                "; case-minus-WT="
                f"{DeterministicLLMProvider._display_scalar(difference_values[key])}"
            )
        elif measurement.get("delta_case_minus_wt") is not None:
            text += (
                "; case-minus-WT="
                f"{DeterministicLLMProvider._display_scalar(measurement['delta_case_minus_wt'])}"
            )
        return text

    @staticmethod
    def _md_mechanism_interpretation(measurement: dict[str, Any]) -> str:
        """Translate a trajectory descriptor into a bounded, falsifiable hypothesis."""

        code = str(measurement.get("code") or "").casefold()
        status = str(measurement.get("status") or "available")
        if status in {"complete_no_go", "unavailable", "not_returned", "failed_qc"}:
            return "This layer is unavailable or excluded and contributes no mechanism direction."
        if "dprime_d3" in code:
            return (
                "Greater backbone deviation or local RMSF in the D-prime/D3 trajectory, "
                "especially together with fewer local contacts, is compatible with increased domain mobility "
                "or altered local packing that could perturb the FVIII-binding region. This is a structural "
                "hypothesis, not a measurement of FVIII affinity."
            )
        if "a2_folded" in code:
            return (
                "A case-WT RMSD/RMSF difference in the folded A2 trajectory can indicate altered "
                "folded-state dynamics, but an equilibrium fragment trajectory cannot establish force-dependent "
                "A2 unfolding or ADAMTS13 cleavage susceptibility."
            )
        if "contact" in code or "masking" in code:
            return (
                "More persistent AIM-A1 contacts are compatible with stronger "
                "A1 masking, whereas fewer contacts are compatible with greater A1 exposure; either bridge remains "
                "hypothetical without replicated dynamics and a platelet-binding experiment."
            )
        if "saltbridge" in code:
            return (
                "Redistribution of the observed electrostatic contacts could alter "
                "AIM-A1 packing, but occupancy changes alone do not establish gain or loss of GPIb binding."
            )
        if "gpiba" in code:
            return (
                "A modeled GPIb-interface contact loss is compatible with altered interface "
                "packing, but this unmatched or simulation-derived proxy is not binding affinity or ristocetin response."
            )
        if "geometry" in code:
            return (
                "The geometry-QC result describes conformational sampling and supports interpretation "
                "of the contact trajectory, but it is not an independent functional experiment."
            )
        return (
            "The observed trajectory difference is a descriptive structural result that may "
            "motivate a mechanism hypothesis but does not by itself establish functional or clinical direction."
        )

    @staticmethod
    def _resource_interpretation(
        source_name: str, measurements: list[dict[str, Any]]
    ) -> tuple[str, str, str]:
        """Return raw results, explicit comparison, and a source-specific mechanism bridge."""

        source_lower = source_name.casefold()
        available = [
            item
            for item in measurements
            if str(item.get("status") or "available")
            not in {"complete_no_go", "unavailable", "not_returned", "failed_qc", "not_available_for_selected_cells"}
        ]
        if "alphagenome" in source_lower:
            scorers = [
                item
                for item in available
                if str(item.get("code") or "").startswith("alphagenome.")
                and not str(item.get("code") or "").startswith(
                    ("alphagenome.raw_", "alphagenome.paired_")
                )
                and not str(item.get("code") or "").endswith("_active")
                and isinstance(item.get("case_value"), dict)
            ]
            raw = "; ".join(
                f"{item.get('code')} case={DeterministicLLMProvider._compact(item.get('case_value'), 180)}"
                for item in scorers
            ) or "No available gene-mask scorer value."
            comparison = (
                "These are ALT-versus-REF effect summaries from the named scorer; zero is a mathematical "
                "no-effect baseline, not a persisted REF prediction. Paired whole-interval maxima were not "
                "used unless a biologically relevant track was explicitly selected."
            )
            mechanism = (
                "Within each modality, the effect summary describes the modeled ALT-versus-REF perturbation. "
                "Splice scores can motivate RNA confirmation, while CAGE/RNA-seq scores can motivate expression "
                "or secretion studies. Magnitudes are neither clinically calibrated nor directly comparable across modalities."
            )
            return raw, comparison, mechanism
        if "boltz" in source_lower:
            raw = "; ".join(
                f"{item.get('code')}: {DeterministicLLMProvider._representative_pair(item)}"
                for item in available
            ) or "No available Boltz measurement."
            comparison = "; ".join(
                f"{item.get('code')} case-minus-WT="
                f"{DeterministicLLMProvider._display_scalar(item.get('delta_case_minus_wt'))}"
                for item in available
                if item.get("delta_case_minus_wt") is not None
            ) or "No matched-WT numerical difference was supplied."
            mechanism = (
                "Changes in iPTM/pTM/complex-pLDDT indicate that the model assigns different confidence to the "
                "case construct or complex geometry. They can prioritize altered packing or interface hypotheses, "
                "but their sign is not binding free energy and cannot define gain or loss of function."
            )
            return raw, comparison, mechanism
        if "md" in source_lower:
            raw = "; ".join(
                f"{item.get('code')}: {DeterministicLLMProvider._representative_pair(item)}"
                for item in available
            ) or "No usable MD layer; excluded layers are listed separately."
            comparison = (
                "Every displayed difference is case minus the assay-matched WT when supplied; within-case windows "
                "are labeled separately and correlated frames are not independent replicates."
            )
            mechanisms = [
                DeterministicLLMProvider._md_mechanism_interpretation(item)
                for item in available[:3]
            ]
            return raw, comparison, " ".join(mechanisms)
        raw = "; ".join(
            f"{item.get('code')}: {DeterministicLLMProvider._representative_pair(item)}"
            for item in available[:4]
        ) or "No available measurement."
        return (
            raw,
            "Reference availability was preserved exactly as supplied.",
            "The observed difference is treated as a hypothesis-generating model result, not a clinical classification.",
        )

    @staticmethod
    def _stage3_result(state: dict[str, Any]) -> dict[str, Any]:
        """Build a strict, evidence-complete non-clinical Stage-3 fixture result.

        The deterministic provider is used for offline and smoke execution.  It
        deliberately abstains from clinical classification, but it must still
        satisfy the same coverage contract as a real reasoning provider so an
        end-to-end run cannot silently turn into the generic validation fallback.
        """

        fhir_evidence = list(state.get("fhir_evidence") or [])
        computational = list(state.get("computational_evidence") or [])
        computational_refs = [str(item["resource_id"]) for item in computational]
        clinical_refs = [
            str(item["resource_id"])
            for item in fhir_evidence
            if item.get("type") == "Observation"
        ][:4]
        support_refs = list(dict.fromkeys(clinical_refs + computational_refs))

        computational_assessments: list[dict[str, Any]] = []
        evidence_checks: list[dict[str, Any]] = []
        modality_assessments: list[dict[str, Any]] = []
        md_layer_assessments: list[dict[str, Any]] = []
        computational_report_lines: list[str] = []
        computational_interpretation_lines: list[str] = []
        computational_boundary_lines: list[str] = []

        for resource in computational:
            evidence_ref = str(resource["resource_id"])
            source_name = str(resource.get("name") or "computational result")
            source_lower = source_name.casefold()
            source_display_name = (
                "AlphaGenome"
                if "alphagenome" in source_lower
                else "Boltz structural model"
                if "boltz" in source_lower
                else "Molecular dynamics (MD)"
                if "md" in source_lower
                else source_name
            )
            measurements = list(resource.get("measurements") or [])
            codes = [str(item.get("code")) for item in measurements if item.get("code")]
            axes = list(
                dict.fromkeys(
                    str(item["biological_axis"])
                    for item in measurements
                    if item.get("biological_axis")
                )
            )
            matched_count = sum(
                isinstance(item.get("matched_reference"), dict)
                and item["matched_reference"].get("values") is not None
                for item in measurements
            )
            statuses = {
                str(item.get("status") or "available") for item in measurements
            }
            observed_result, reference_comparison, mechanism_interpretation = (
                DeterministicLLMProvider._resource_interpretation(source_name, measurements)
            )
            protocol_note = next(
                (
                    note
                    for note in resource.get("notes", [])
                    if isinstance(note, dict)
                    and isinstance(note.get("mechanism_assessment"), dict)
                ),
                {},
            )
            protocol_assessment = (
                dict(protocol_note.get("mechanism_assessment") or {})
                if protocol_note
                else {}
            )
            supports = [str(item) for item in protocol_assessment.get("supports") or []]
            contradicts = [
                str(item) for item in protocol_assessment.get("contradicts") or []
            ]
            indeterminate = [
                str(item) for item in protocol_assessment.get("indeterminate") or []
            ]
            target_mechanisms = [
                str(coding.get("code"))
                for coding in (resource.get("code") or {}).get("coding", [])
                if coding.get("code")
            ]
            target = target_mechanisms[0] if target_mechanisms else None
            signal_assessment = (
                "supports"
                if target and target in supports
                else "contradicts"
                if target and target in contradicts
                else "context_only"
            )
            protocol_reasons = [
                str(item) for item in protocol_assessment.get("reasons") or []
            ]
            if signal_assessment in {"supports", "contradicts"}:
                mechanism_interpretation = (
                    f"{mechanism_interpretation} The validated protocol assessment "
                    f"{signal_assessment} {target}: {'; '.join(protocol_reasons)}"
                ).strip()
            qc = dict(protocol_note.get("qc") or {}) if protocol_note else {}
            if qc:
                reference_comparison = (
                    f"{reference_comparison} Protocol QC passed={qc.get('passed')}; "
                    f"failures={qc.get('failures') or []}."
                )
            protocol_limitations = [
                str(item) for item in protocol_note.get("limitations") or []
            ] if protocol_note else []
            affected_mechanisms = list(
                dict.fromkeys([*axes, *supports, *contradicts, *indeterminate])
            )
            computational_assessments.append(
                {
                    "source_name": source_display_name,
                    "evidence_ref": evidence_ref,
                    "signal_assessment": signal_assessment,
                    "observed_result": observed_result,
                    "reference_comparison": reference_comparison,
                    "mechanism_interpretation": mechanism_interpretation,
                    "affected_mechanisms": affected_mechanisms,
                    "alternative_explanations": protocol_limitations or [
                        "Model or trajectory variation can produce descriptive differences without a validated functional effect."
                    ],
                    "confidence": (
                        protocol_assessment.get("confidence")
                        if protocol_assessment.get("confidence") in {"low", "moderate", "high"}
                        else "low"
                    ),
                }
            )
            evidence_checks.append(
                {
                    "evidence_ref": evidence_ref,
                    "measured_outcome": ", ".join(codes),
                    "comparison_kind": (
                        "case_vs_matched_reference" if matched_count else "within_case_or_model_only"
                    ),
                    "interpretation": (
                        f"Values and comparator availability were audited; protocol direction is {signal_assessment}."
                    ),
                    "bridge_evidence_refs": [],
                }
            )

            if "alphagenome" in source_lower or any(
                code.startswith("alphagenome.") for code in codes
            ):
                by_modality: dict[str, list[dict[str, Any]]] = {}
                for measurement in measurements:
                    code = str(measurement.get("code") or "")
                    status = str(measurement.get("status") or "available")
                    if not code.startswith(("alphagenome.raw_", "alphagenome.paired_")):
                        continue
                    if status not in {"available", "success"}:
                        continue
                    modality = measurement.get("modality", measurement.get("output_type"))
                    if modality:
                        by_modality.setdefault(str(modality), []).append(measurement)
                for modality, raw_measurements in sorted(by_modality.items()):
                    scorer = next(
                        (
                            measurement
                            for measurement in measurements
                            if measurement.get("modality", measurement.get("output_type")) == modality
                            and str(measurement.get("status") or "available") in {"available", "success"}
                            and str(measurement.get("code") or "").startswith("alphagenome.")
                            and not str(measurement.get("code") or "").startswith(
                                ("alphagenome.raw_", "alphagenome.paired_")
                            )
                        ),
                        None,
                    )
                    paired = next(
                        (
                            measurement
                            for measurement in raw_measurements
                            if str(measurement.get("code") or "").startswith("alphagenome.paired_")
                        ),
                        None,
                    )
                    if scorer is not None:
                        paired_disposition = (
                            "not_selected_scope_not_relevant" if paired is not None else "not_available"
                        )
                        limitations = (
                            [
                                "The supplied paired raw maximum summarizes a whole interval and was not selected as a biologically scoped track comparison."
                            ]
                            if paired is not None
                            else []
                        )
                        modality_assessments.append(
                            {
                                "evidence_ref": evidence_ref,
                                "modality": modality,
                                "status": "available",
                                "measurement_codes": [str(scorer["code"])],
                                "comparison_scope": "gene_mask_scorer",
                                "paired_measurement_disposition": paired_disposition,
                                "track_or_biosample": [],
                                "units": None,
                                "ref_value": None,
                                "alt_value": None,
                                "delta_value": None,
                                "observed_comparison": DeterministicLLMProvider._compact(
                                    scorer.get("case_value"), 300
                                ),
                                "interpretation": (
                                    "The gene-mask effect score is recorded descriptively without treating zero as a persisted REF prediction."
                                ),
                                "role": "descriptive computational context",
                                "limitations": limitations,
                            }
                        )
                    elif paired is not None and paired.get("track_pairs"):
                        pair = paired["track_pairs"][0]
                        metadata = pair.get("track_metadata") or {}
                        track_name = str(
                            metadata.get("name") or metadata.get("biosample_name") or modality
                        )
                        definition = paired.get("official_output_definition") or {}
                        modality_assessments.append(
                            {
                                "evidence_ref": evidence_ref,
                                "modality": modality,
                                "status": "available",
                                "measurement_codes": [str(paired["code"])],
                                "comparison_scope": "paired_raw_track",
                                "paired_measurement_disposition": "selected",
                                "track_or_biosample": [track_name],
                                "units": definition.get("units"),
                                "ref_value": pair.get("ref_at_peak"),
                                "alt_value": pair.get("alt_at_peak"),
                                "delta_value": pair.get("delta_at_peak"),
                                "observed_comparison": "First supplied paired track, values copied without directional interpretation.",
                                "interpretation": "Descriptive paired raw-track comparison.",
                                "role": "descriptive computational context",
                                "limitations": ["A single automatically selected track is not a clinical calibration."],
                            }
                        )

            md_measurements = [
                measurement
                for measurement in measurements
                if str(measurement.get("code") or "").startswith("md.")
            ]
            for measurement in md_measurements:
                status = str(measurement.get("status") or "available")
                excluded = status in {
                    "complete_no_go",
                    "unavailable",
                    "not_returned",
                    "failed_qc",
                }
                matched = measurement.get("matched_reference") or {}
                reference_value = matched.get("values") if isinstance(matched, dict) else None
                difference = (
                    (measurement.get("derived_case_minus_matched_reference") or {}).get("values")
                    if isinstance(measurement.get("derived_case_minus_matched_reference"), dict)
                    else None
                )
                if difference is None and reference_value is not None:
                    difference = measurement.get("delta_case_minus_wt")
                semantics = (
                    measurement.get("official_or_pipeline_semantics")
                    or measurement.get("official_semantics")
                    or measurement.get("method_definition")
                    or "Supplied MD trajectory descriptor."
                )
                md_alternatives: list[str] = []
                if not excluded:
                    md_alternatives.append(
                        "Correlated frames and finite trajectory sampling are not independent experimental replication."
                    )
                    if isinstance(matched, dict) and matched.get("same_initial_preparation") is False:
                        md_alternatives.append(
                            "Case and WT used different initial preparation paths, so the apparent difference may reflect setup history and must be down-weighted."
                        )
                md_layer_assessments.append(
                    {
                        "evidence_ref": evidence_ref,
                        "measurement_code": str(measurement["code"]),
                        "status": status,
                        "comparison_kind": (
                            "unavailable"
                            if excluded
                            else "case_vs_matched_wt"
                            if reference_value is not None
                            else "within_case_only"
                        ),
                        "case_value": None if excluded else measurement.get("case_value"),
                        "reference_value": None if excluded else reference_value,
                        "observed_difference": None if excluded else difference,
                        "physical_meaning": DeterministicLLMProvider._compact(semantics, 800),
                        "mechanism_interpretation": DeterministicLLMProvider._md_mechanism_interpretation(
                            measurement
                        ),
                        "mechanism_contribution": "unavailable" if excluded else "context_only",
                        "alternative_explanations": md_alternatives,
                        "bridge_evidence_refs": [],
                        "confidence": "low",
                    }
                )

            if md_measurements:
                md_summary = "; ".join(
                    f"{item.get('code')}: {DeterministicLLMProvider._representative_pair(item)}"
                    for item in md_measurements
                    if str(item.get("status") or "available")
                    not in {"complete_no_go", "unavailable", "not_returned", "failed_qc"}
                )
                computational_report_lines.append(
                    f"- **MD:** {md_summary or 'no usable layer'} "
                    f"[{evidence_ref}]"
                )
                computational_interpretation_lines.append(
                    f"- **MD hypothesis:** {mechanism_interpretation} [{evidence_ref}]"
                )
                computational_boundary_lines.append(
                    f"- **MD boundary:** finite, correlated trajectory sampling is not functional replication; "
                    f"source-specific protocol limitations apply. [{evidence_ref}]"
                )
            elif "alphagenome" in source_lower:
                focus_codes = {
                    "alphagenome.cage",
                    "alphagenome.rna_seq",
                    "alphagenome.splice_junctions",
                    "alphagenome.splice_sites",
                    "alphagenome.splice_site_usage",
                }
                focused = [
                    item for item in measurements if str(item.get("code") or "") in focus_codes
                ]
                focused_parts = []
                for item in focused:
                    value = item.get("case_value")
                    if isinstance(value, dict) and "absolute_max" in value:
                        value = value["absolute_max"]
                    focused_parts.append(
                        f"{item.get('code')} absolute_max="
                        f"{DeterministicLLMProvider._display_scalar(value)}"
                    )
                focused_text = "; ".join(focused_parts)
                computational_report_lines.append(
                    f"- **AlphaGenome:** {focused_text or observed_result} [{evidence_ref}]"
                )
                computational_interpretation_lines.append(
                    f"- **AlphaGenome hypothesis:** {mechanism_interpretation} [{evidence_ref}]"
                )
                computational_boundary_lines.append(
                    f"- **AlphaGenome boundary:** scores are not clinically calibrated or directly comparable "
                    f"across modalities. [{evidence_ref}]"
                )
            else:
                computational_report_lines.append(
                    f"- **{source_display_name}:** {observed_result} [{evidence_ref}]"
                )
                computational_interpretation_lines.append(
                    f"- **{source_display_name} hypothesis:** {mechanism_interpretation} [{evidence_ref}]"
                )
                computational_boundary_lines.append(
                    f"- **{source_display_name} boundary:** model-confidence changes are not affinity or function. "
                    f"[{evidence_ref}]"
                )

        if not evidence_checks and clinical_refs:
            evidence_checks.append(
                {
                    "evidence_ref": clinical_refs[0],
                    "measured_outcome": "Supplied structured clinical observation",
                    "interpretation": "Observation retained without autonomous subtype inference.",
                }
            )

        clinical_citations = " ".join(f"[{ref}]" for ref in clinical_refs)
        computational_citations = " ".join(f"[{ref}]" for ref in computational_refs)
        report_lines = [
            "## Current conclusion",
            "",
            (
                "The deterministic offline integration completed the evidence contract but does not "
                "make an autonomous VWD subtype classification. The current result is unresolved and "
                "requires expert interpretation."
            ),
            "",
            "## Clinical phenotype",
            "",
            (
                "The supplied clinical observations were preserved for review " + clinical_citations + "."
                if clinical_refs
                else "No agent-visible clinical Observation was supplied in this fixture."
            ),
            "",
            "## Variant/database/literature",
            "",
            (
                "The available structured evidence snapshot was retained without importing an evaluation label "
                + (clinical_citations or computational_citations)
                + "."
            ),
            "",
            "## Computational mechanism",
            "",
            "### Observed data",
            "",
            *(
                computational_report_lines
                or ["No computational Observation was supplied in this fixture."]
            ),
            "",
            "### Mechanistic interpretation",
            "",
            *(
                computational_interpretation_lines
                or ["No computational mechanism hypothesis was generated."]
            ),
            "",
            "### Evidence boundary",
            "",
            *(
                computational_boundary_lines
                or ["No computational evidence was available for boundary assessment."]
            ),
            "",
            "## Uncertainty and recommended confirmation",
            "",
            "A domain expert should integrate the structured observations and select discriminating functional confirmation before clinical use.",
        ]

        subtype_refs = support_refs[:4]
        return {
            "report_markdown": "\n".join(report_lines),
            "subtype_assessments": [],
            "computational_assessments": computational_assessments,
            "overall_confidence": "low",
            "abstention": True,
            "expert_review_required": True,
            "supporting_evidence_refs": support_refs,
            "contradicting_evidence_refs": [],
            "missing_information": [
                "Clinical interpretation by a reasoning-capable provider and expert review"
            ],
            "recommended_next_steps": [
                {
                    "action_code": "EXPERT_REVIEW",
                    "priority": 1,
                    "rationale": (
                        "Review the evidence-complete deterministic report before clinical interpretation."
                    ),
                    "evidence_refs": subtype_refs,
                }
            ],
            "evidence_checks": evidence_checks,
            "modality_assessments": modality_assessments,
            "md_layer_assessments": md_layer_assessments,
        }

    def complete_json(self, system_prompt: str, user_prompt: str) -> dict[str, Any]:
        try:
            state = json.loads(user_prompt)
        except json.JSONDecodeError:
            state = {}
        if state.get("stage") == "mechanism_reasoning_and_report":
            return self._stage3_result(state)
        evidence = state.get("evidence", [])
        computational = state.get("computational_evidence", [])
        conflicts = state.get("evidence_conflicts", [])
        missing = state.get("evidence_missing", [])
        actions = state.get("recommended_actions", [])
        variants = state.get("variants", [])
        mechanism_analysis = state.get("mechanism_analysis")
        if mechanism_analysis:
            summary = str(mechanism_analysis)
            return {
                "summary": summary,
                "abstention": True,
                "expert_review_required": True,
                "candidate_subtypes": [],
            }
        else:
            summary = (
                f"Retrospective review integrated {len(evidence)} FHIR and "
                f"{len(computational)} local computational evidence resources across "
                f"{len(variants)} reported variant(s), identified {len(conflicts)} structured evidence issue(s), "
                f"and found {len(missing)} missing evidence item(s). "
            )
        if actions:
            summary += "The evidence-constrained second-level plan prioritizes " + ", ".join(actions) + ". "
        tendencies = state.get("subtype_tendencies", [])
        if tendencies:
            tendency_text = ", ".join(
                f"{item['subtype_label']} (score {item['score']}, {item['confidence']})" for item in tendencies
            )
            summary += "Current subtype tendencies are " + tendency_text + ". "
        if state.get("second_level_status") == "not_available":
            summary += (
                "All requested second-level tests were explicitly unavailable in this retrospective environment; "
                "no values were imputed. "
            )
        summary += "The system abstains from autonomous diagnosis and requires expert review."
        return {
            "summary": summary,
            "abstention": True,
            "expert_review_required": True,
            "candidate_subtypes": [],
        }


class AzureOpenAIProvider:
    name = "azure_openai"
    version = "chat-completions-rest-v2"
    # The clinical workflow may use one extra, bounded pre-report evidence-gap
    # decision for real LLM providers. Test/deterministic providers opt out.
    enable_reasoning_gap_review = True

    def __init__(
        self,
        endpoint: str,
        api_key: str,
        deployment: str,
        api_version: str = "2024-10-21",
        timeout: float = 30.0,
        use_json_mode: bool = True,
        max_completion_tokens: int = 8192,
    ):
        self.endpoint = endpoint.rstrip("/")
        self.api_key = api_key
        self.deployment = deployment
        self.api_version = api_version
        self.timeout = timeout
        self.use_json_mode = use_json_mode
        if max_completion_tokens <= 0:
            raise ValueError("max_completion_tokens must be positive")
        self.max_completion_tokens = max_completion_tokens

    @staticmethod
    def _normalize_deployment(value: str) -> str:
        return value.removeprefix("azure/").strip()

    @classmethod
    def from_env(cls) -> "AzureOpenAIProvider":
        load_dotenv()
        endpoint = os.getenv("AZURE_OPENAI_ENDPOINT")
        api_key = os.getenv("AZURE_OPENAI_API_KEY")
        deployment = os.getenv("AZURE_OPENAI_DEPLOYMENT") or os.getenv("SUBAGENT_MODEL_NAME")
        if not endpoint or not api_key or not deployment:
            raise RuntimeError(
                "Azure OpenAI requires AZURE_OPENAI_ENDPOINT, AZURE_OPENAI_API_KEY, "
                "and AZURE_OPENAI_DEPLOYMENT or SUBAGENT_MODEL_NAME."
            )
        return cls(
            endpoint=endpoint,
            api_key=api_key,
            deployment=cls._normalize_deployment(deployment),
            api_version=os.getenv("AZURE_OPENAI_API_VERSION", "2024-10-21"),
            # Full evidence-integration prompts include auditable FHIR excerpts
            # and a strict report schema; 30 seconds is too short for the
            # configured reasoning deployments even when acquisition calls are
            # fast. The environment can still lower/raise this explicitly.
            timeout=float(os.getenv("AZURE_OPENAI_TIMEOUT", "120")),
            use_json_mode=os.getenv("AZURE_OPENAI_JSON_MODE", "1") not in {"0", "false", "False"},
            max_completion_tokens=int(os.getenv("AZURE_OPENAI_MAX_COMPLETION_TOKENS", "8192")),
        )

    def complete_json(self, system_prompt: str, user_prompt: str) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "messages": [
                {"role": "system", "content": system_prompt},
                {"role": "user", "content": user_prompt},
            ],
            "temperature": 0,
            "max_completion_tokens": self.max_completion_tokens,
        }
        if self.use_json_mode:
            payload["response_format"] = {"type": "json_object"}
        url = (
            f"{self.endpoint}/openai/deployments/{self.deployment}/chat/completions"
            f"?api-version={self.api_version}"
        )
        self.last_transport_events = []
        for attempt in range(1, 4):
            try:
                response = httpx.post(
                    url, headers={"api-key": self.api_key, "Content-Type": "application/json"},
                    json=payload, timeout=self.timeout,
                )
            except httpx.ConnectError:
                # A TLS/connection establishment failure precedes inference. Never retry an
                # ambiguous read timeout, truncated draft or semantic failure here.
                self.last_transport_events.append({"attempt": attempt, "status": "connect_error"})
                if attempt == 3:
                    raise
                time.sleep(attempt)
                continue
            self.last_transport_events.append({"attempt": attempt, "status": response.status_code})
            if response.status_code != 429 or attempt == 3:
                break
            try:
                delay = float(response.headers.get("retry-after", "30"))
            except ValueError:
                break
            if not 0 <= delay <= 60:
                break  # Do not retry earlier than a long server-prescribed cooldown.
            self.last_transport_events[-1]["retry_after_seconds"] = delay
            time.sleep(delay)
        if response.status_code >= 400:
            raise RuntimeError(
                f"Azure OpenAI request failed with HTTP {response.status_code}: {response.text}"
            )
        response_payload = response.json()
        choices = response_payload.get("choices") or []
        if not choices:
            raise ValueError("Azure OpenAI response contained no choices")
        choice = choices[0]
        finish_reason = choice.get("finish_reason")
        if finish_reason == "length":
            raise ValueError(
                "Azure OpenAI JSON was truncated at "
                f"max_completion_tokens={self.max_completion_tokens}; no automatic paid retry was attempted"
            )
        content = (choice.get("message") or {}).get("content")
        if not isinstance(content, str) or not content.strip():
            raise ValueError(f"Azure OpenAI returned empty JSON content (finish_reason={finish_reason!r})")
        try:
            parsed = json.loads(content)
        except json.JSONDecodeError as exc:
            raise ValueError(
                f"Azure OpenAI returned invalid JSON (finish_reason={finish_reason!r}); "
                "no automatic paid retry was attempted"
            ) from exc
        if not isinstance(parsed, dict):
            raise ValueError("Azure OpenAI JSON response must be an object")
        # Stage-specific Pydantic contracts are validated by the caller. Keeping
        # the transport provider schema-neutral allows the same model endpoint to
        # drive acquisition decisions and final clinical-reasoning output.
        return parsed
