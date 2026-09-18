from __future__ import annotations

import json
from typing import Any

from pydantic import ValidationError

from .azure import DeterministicLLMProvider, LLMProvider
from .prompts import ACQUISITION_SYSTEM_PROMPT
from .schemas import AcquisitionDecision, MechanismHypothesisSet, PatientCase, VariantContext
from .tools.base import ToolRequest, ToolResponse
from .tools.fhir import FHIRBundle
from .tools.matrix import EvidenceToolMatrix
from .tools.computational_panel import compact_missense


AGENT_TOOL_CATALOG: dict[str, dict[str, Any]] = {
    "fhir_evidence_store": {
        "operation": "search_evidence",
        "purpose": "Search supplied clinical, guideline, and computational-model FHIR resources.",
        "arguments": {
            "category": {"type": "string", "enum": ["clinical", "guideline", "computational", "all"]},
            "query": {"type": "string"},
            "limit": {"type": "integer", "minimum": 1, "maximum": 50},
        },
    },
    "ensembl_variant_recoder": {
        "operation": "normalize_variant",
        "purpose": "Normalize HGVS and obtain hgvsg, rsID, and GRCh38 chrom/pos/ref/alt.",
        "arguments": {"hgvs_c": "string"},
    },
    "vwf_domain_annotator": {
        "operation": "annotate_domain",
        "purpose": "Map a protein change to the canonical VWF mature-protein domain.",
        "arguments": {"hgvs_p": "string"},
    },
    "gnomad_graphql": {
        "operation": "population_frequency",
        "purpose": "Retrieve population frequency after Ensembl normalization.",
        "arguments": {"chrom": "string", "pos": "integer", "ref": "string", "alt": "string"},
    },
    "open_cravat": {
        "operation": "variant_annotation",
        "purpose": "Retrieve ClinVar and calibrated predictor annotations after normalization.",
        "arguments": {"chrom": "string", "pos": "integer", "ref": "string", "alt": "string"},
    },
    "clingen_erepo": {
        "operation": "expert_classification",
        "purpose": "Retrieve ClinGen expert assertions for the variant.",
        "arguments": {"hgvs_c": "string", "hgvsg": "string|null"},
    },
    "pubmed_eutils": {
        "operation": "literature_search",
        "purpose": "Run an agent-authored PubMed query and obtain abstracts/full-text availability.",
        "arguments": {"query": "string", "retmax": 5},
    },
    "pubmed_full_text_search": {
        "operation": "full_text_search",
        "purpose": "Code-as-search over retrieved PMC full text; returns bounded contextual excerpts.",
        "arguments": {"terms": ["string"], "max_excerpts": 6},
    },
    "hgmd": {
        "operation": "licensed_classification",
        "purpose": "Retrieve licensed HGMD evidence if configured; otherwise returns disabled.",
        "arguments": {},
    },
}


# These providers already implement their own bounded HTTP retry policy. Once one
# of them has returned success/not-found/disabled/error for a variant, changing
# superficial arguments must not turn the acquisition loop into repeated calls.
SINGLE_ATTEMPT_TOOLS = {
    "ensembl_variant_recoder",
    "vwf_domain_annotator",
    "gnomad_graphql",
    "open_cravat",
    "clingen_erepo",
    "hgmd",
}

# Semantic refinement is an agent decision, not a hidden tool fallback. Exact
# duplicate calls are still rejected, and each refinable literature tool is
# bounded independently.
MAX_AGENT_REFINEMENTS = {
    "pubmed_eutils": 3,
    "pubmed_full_text_search": 3,
}

# These calls are only reliable after the normalizer has supplied the canonical
# identifiers they consume. A premature planner choice is rejected without
# consuming the provider's single allowed attempt.
NORMALIZATION_PREREQUISITES: dict[str, tuple[str, ...]] = {
    "gnomad_graphql": ("chrom", "pos", "ref", "alt"),
    "open_cravat": ("chrom", "pos", "ref", "alt"),
    "clingen_erepo": ("hgvsg",),
}


class AgenticEvidenceAcquirer:
    """LLM-directed, FHIR-native evidence acquisition loop."""

    def __init__(
        self,
        *,
        llm_provider: LLMProvider,
        matrix: EvidenceToolMatrix,
        max_rounds_per_variant: int = 20,
        required_tools: set[str] | None = None,
    ):
        self.llm_provider = llm_provider
        self.matrix = matrix
        self.max_rounds_per_variant = max_rounds_per_variant
        self.required_tools = required_tools or set()

    def _missing_coverage(self, bundle: FHIRBundle, seen_refs: set[str], audit: list[dict[str, Any]]) -> list[str]:
        missing = _missing_required_coverage(bundle, seen_refs, audit)
        attempted = {
            event.get("tool") for event in audit
            if event.get("tool_status") in {"success", "not_found", "error", "disabled"}
            and not event.get("redundant_call_rejected")
            and not event.get("prerequisite_rejected")
        }
        normalization_failed = any(
            event.get("tool") == "ensembl_variant_recoder"
            and event.get("tool_status") in {"not_found", "error", "disabled"}
            for event in audit
        )
        for tool in sorted(self.required_tools - attempted):
            if normalization_failed and tool in NORMALIZATION_PREREQUISITES:
                continue  # report the failed prerequisite rather than invent coordinates
            missing.append(f"uninspected_source:{tool}")
        return missing

    def acquire(
        self,
        *,
        case: PatientCase,
        bundle: FHIRBundle,
        hypotheses: MechanismHypothesisSet | None = None,
    ) -> tuple[FHIRBundle, list[dict[str, Any]], list[dict[str, Any]], set[str], bool]:
        audit: list[dict[str, Any]] = []
        provider_calls: list[dict[str, Any]] = []
        seen_refs: set[str] = set()
        acquisition_complete = True
        merged = _copy_bundle(bundle)
        for variant in case.variants:
            variant_audit, variant_calls, variant_seen, variant_complete = self._acquire_variant(
                case=case,
                variant=variant,
                bundle=merged,
                hypotheses=hypotheses,
            )
            audit.extend(variant_audit)
            provider_calls.extend(variant_calls)
            seen_refs.update(variant_seen)
            acquisition_complete = acquisition_complete and variant_complete
            for event in variant_audit:
                response_bundle = event.get("tool_output_bundle")
                if isinstance(response_bundle, dict) and event.get("tool") != "fhir_evidence_store":
                    _merge_bundle(merged, FHIRBundle.model_validate(response_bundle))
        return merged, audit, provider_calls, seen_refs, acquisition_complete

    def _acquire_variant(
        self,
        *,
        case: PatientCase,
        variant: VariantContext,
        bundle: FHIRBundle,
        hypotheses: MechanismHypothesisSet | None,
    ) -> tuple[list[dict[str, Any]], list[dict[str, Any]], set[str], bool]:
        audit: list[dict[str, Any]] = []
        provider_calls: list[dict[str, Any]] = []
        seen_refs: set[str] = set()
        normalized: dict[str, Any] = {}
        executed: set[str] = set()
        completed_single_attempt_tools: set[str] = set()
        completed_fhir_categories: set[str] = set()
        tool_call_counts: dict[str, int] = {}
        deterministic_queue = self._deterministic_queue(variant, hypotheses)
        acquisition_complete = False

        for round_index in range(1, self.max_rounds_per_variant + 1):
            prompt_payload = self._prompt_payload(
                case=case,
                variant=variant,
                bundle=bundle,
                normalized=normalized,
                audit=audit,
                round_index=round_index,
                hypotheses=hypotheses,
            )
            user_prompt = json.dumps(prompt_payload, ensure_ascii=False)
            raw_decision: dict[str, Any]
            if isinstance(self.llm_provider, DeterministicLLMProvider):
                raw_decision = deterministic_queue.pop(0) if deterministic_queue else {
                    "action": "finish",
                    "tool": None,
                    "operation": None,
                    "arguments": {},
                    "rationale": "Deterministic test/offline acquisition plan completed.",
                }
                planner_mode = "deterministic_fallback"
            else:
                raw_decision = self.llm_provider.complete_json(ACQUISITION_SYSTEM_PROMPT, user_prompt)
                planner_mode = "llm"
            transport_events = list(getattr(self.llm_provider, "last_transport_events", []))
            try:
                decision = AcquisitionDecision.model_validate(raw_decision)
            except ValidationError as exc:
                audit.append(
                    {
                        "stage": "acquisition",
                        "round": round_index,
                        "variant_id": variant.source_row_id,
                        "planner_mode": planner_mode,
                        "system_prompt": ACQUISITION_SYSTEM_PROMPT,
                        "user_prompt": prompt_payload,
                        "raw_decision": raw_decision,
                        "validation_error": str(exc),
                    }
                )
                provider_calls.append(
                    {
                        "provider": self.llm_provider.name,
                        "version": self.llm_provider.version,
                        "stage": "acquisition_planner",
                        "case_id": case.patient_id,
                        "variant_id": variant.source_row_id,
                        "status": "invalid_json_contract",
                        "automatic_retry": False,
                    }
                )
                break

            planner_call = {
                "provider": self.llm_provider.name,
                "version": self.llm_provider.version,
                "deployment": getattr(self.llm_provider, "deployment", None),
                "stage": "acquisition_planner",
                "case_id": case.patient_id,
                "variant_id": variant.source_row_id,
                "round": round_index,
                "status": "ok",
                "decision": decision.action,
                "hypothesis_ids": decision.hypothesis_ids,
                "evidence_goal": decision.evidence_goal,
            }
            provider_calls.append(planner_call)
            if decision.action == "finish":
                missing_local_coverage = self._missing_coverage(bundle, seen_refs, audit)
                audit.append(
                    {
                        "stage": "acquisition",
                        "round": round_index,
                        "variant_id": variant.source_row_id,
                        "planner_mode": planner_mode,
                        "system_prompt": ACQUISITION_SYSTEM_PROMPT,
                        "user_prompt": prompt_payload,
                        "raw_decision": raw_decision,
                        "validated_decision": decision.model_dump(mode="json"),
                        "finish_rejected": bool(missing_local_coverage),
                        "coverage_feedback": (
                            f"Inspect available local FHIR collection(s) before finishing: {missing_local_coverage}"
                            if missing_local_coverage
                            else "Required local FHIR collections were inspected."
                        ),
                    }
                )
                if missing_local_coverage:
                    continue
                acquisition_complete = True
                break

            assert decision.tool is not None and decision.operation is not None
            arguments = self._resolve_arguments(
                tool=decision.tool,
                arguments=decision.arguments,
                variant=variant,
                normalized=normalized,
            )
            missing_prerequisites = [
                key
                for key in NORMALIZATION_PREREQUISITES.get(decision.tool, ())
                if normalized.get(key) in (None, "")
            ]
            if missing_prerequisites:
                reason = (
                    f"{decision.tool} requires successful Ensembl normalization before use; "
                    f"missing normalized field(s): {', '.join(missing_prerequisites)}. "
                    "Call ensembl_variant_recoder first. This rejection does not consume the "
                    "provider's single allowed attempt."
                )
                provider_calls.append(
                    {
                        "provider": "acquisition_policy",
                        "version": "normalization-prerequisite-v1",
                        "stage": "acquisition_policy",
                        "operation": decision.operation,
                        "case_id": case.patient_id,
                        "variant_id": variant.source_row_id,
                        "status": "rejected",
                        "diagnostics": [reason],
                    }
                )
                audit.append(
                    {
                        "stage": "acquisition",
                        "round": round_index,
                        "variant_id": variant.source_row_id,
                        "planner_mode": planner_mode,
                        "system_prompt": ACQUISITION_SYSTEM_PROMPT,
                        "user_prompt": prompt_payload,
                        "raw_decision": raw_decision,
                        "validated_decision": decision.model_dump(mode="json"),
                        "tool": decision.tool,
                        "operation": decision.operation,
                        "resolved_arguments": arguments,
                        "tool_status": "rejected",
                        "prerequisite_rejected": True,
                        "redundant_call_rejected": False,
                        "tool_diagnostics": [reason],
                        "tool_output_summary": [],
                    }
                )
                continue
            signature = json.dumps(
                [decision.tool, decision.operation, arguments], ensure_ascii=False, sort_keys=True, default=str
            )
            fhir_category = str(arguments.get("category", "all")).casefold()
            redundant_reason: str | None = None
            if decision.tool in completed_single_attempt_tools:
                redundant_reason = (
                    f"{decision.tool} already returned a terminal result for this variant; "
                    "the provider's bounded retry policy has already been applied"
                )
            elif (decision.tool == "fhir_evidence_store" and fhir_category in completed_fhir_categories
                  and fhir_category not in _missing_required_coverage(bundle, seen_refs, audit)):
                redundant_reason = f"FHIR collection {fhir_category!r} was already inspected successfully"
            elif signature in executed:
                redundant_reason = "Duplicate identical tool call rejected"
            elif decision.tool in MAX_AGENT_REFINEMENTS and tool_call_counts.get(decision.tool, 0) >= MAX_AGENT_REFINEMENTS[decision.tool]:
                redundant_reason = (
                    f"{decision.tool} reached its maximum of "
                    f"{MAX_AGENT_REFINEMENTS[decision.tool]} agent-visible semantic attempts"
                )

            if redundant_reason:
                response = _duplicate_response(decision.tool, decision.operation, redundant_reason)
            elif decision.tool not in AGENT_TOOL_CATALOG:
                response = _invalid_tool_response(decision.tool, decision.operation)
            else:
                executed.add(signature)
                tool_call_counts[decision.tool] = tool_call_counts.get(decision.tool, 0) + 1
                response = self.matrix.registry.invoke(
                    decision.tool,
                    ToolRequest(
                        operation=decision.operation,
                        patient_id=case.patient_id,
                        variant_id=variant.source_row_id,
                        parameters=arguments,
                        input=bundle,
                    ),
                )
                if decision.tool in SINGLE_ATTEMPT_TOOLS:
                    completed_single_attempt_tools.add(decision.tool)
                if decision.tool == "fhir_evidence_store" and response.status == "success":
                    completed_fhir_categories.add(fhir_category)
            if decision.tool == "ensembl_variant_recoder" and response.status == "success":
                normalized.update(self.matrix._normalized_parameters(response))
            output_refs = _resource_refs(response.output)
            seen_refs.update(output_refs)
            if decision.tool != "fhir_evidence_store":
                _merge_bundle(bundle, response.output)
            provider_calls.append(
                {
                    "provider": response.tool,
                    "version": getattr(self.matrix.registry.tools.get(response.tool), "version", None),
                    "stage": "acquisition_tool",
                    "operation": response.operation,
                    "case_id": case.patient_id,
                    "variant_id": variant.source_row_id,
                    "status": response.status,
                    "cache_hit": response.cache_hit,
                    "diagnostics": response.diagnostics,
                }
            )
            audit.append(
                {
                    "stage": "acquisition",
                    "round": round_index,
                    "variant_id": variant.source_row_id,
                    "planner_mode": planner_mode,
                    "system_prompt": ACQUISITION_SYSTEM_PROMPT,
                    "user_prompt": prompt_payload,
                    "raw_decision": raw_decision,
                    "validated_decision": decision.model_dump(mode="json"),
                    "tool": decision.tool,
                    "operation": decision.operation,
                    "resolved_arguments": arguments,
                    "tool_status": response.status,
                    "redundant_call_rejected": bool(redundant_reason),
                    "tool_diagnostics": response.diagnostics,
                    "tool_output_summary": summarize_fhir_bundle(response.output, max_text=2200),
                    "tool_output_bundle": response.output.model_dump(mode="json"),
                    "planner_transport_events": transport_events,
                }
            )
        if not acquisition_complete:
            audit.append(
                {
                    "stage": "acquisition",
                    "round": self.max_rounds_per_variant,
                    "variant_id": variant.source_row_id,
                    "termination": "round_limit_or_invalid_decision",
                    "acquisition_complete": False,
                    "coverage_feedback": self._missing_coverage(bundle, seen_refs, audit),
                }
            )
        return audit, provider_calls, seen_refs, acquisition_complete

    def _prompt_payload(
        self,
        *,
        case: PatientCase,
        variant: VariantContext,
        bundle: FHIRBundle,
        normalized: dict[str, Any],
        audit: list[dict[str, Any]],
        round_index: int,
        hypotheses: MechanismHypothesisSet | None = None,
    ) -> dict[str, Any]:
        inventory: dict[str, int] = {}
        for resource in bundle.resources():
            resource_type = str(resource.get("resourceType", "Unknown"))
            inventory[resource_type] = inventory.get(resource_type, 0) + 1
        call_ledger = [
            {
                "round": event.get("round"),
                "tool": event.get("tool"),
                "operation": event.get("operation"),
                "arguments": event.get("resolved_arguments"),
                "status": event.get("tool_status"),
                "redundant_call_rejected": event.get("redundant_call_rejected", False),
                "feedback": event.get("coverage_feedback"),
            }
            for event in audit
            if event.get("tool") or event.get("validated_decision", {}).get("action") == "finish"
        ]
        recent_results = [
            {
                "round": event.get("round"),
                "tool": event.get("tool"),
                "status": event.get("tool_status"),
                "result": event.get("tool_output_summary"),
            }
            for event in audit[-3:]
            if event.get("tool")
        ]
        missing_coverage = self._missing_coverage(
            bundle,
            _seen_refs_from_audit(audit),
            audit,
        )
        tried_tools = {
            str(event.get("tool"))
            for event in audit
            if event.get("tool")
            and not event.get("redundant_call_rejected")
            and not event.get("prerequisite_rejected")
        }
        untried_tools = sorted(set(AGENT_TOOL_CATALOG) - tried_tools)
        rounds_remaining = self.max_rounds_per_variant - round_index + 1
        if not missing_coverage and rounds_remaining <= 2:
            next_action_guidance = (
                "All mandatory coverage is satisfied and no time remains for a useful inspect-and-refine cycle. "
                "Return action=finish now."
            )
        elif not missing_coverage:
            next_action_guidance = (
                "Mandatory coverage is satisfied. Consider whether the acquired evidence explains the "
                "observed computational mechanisms and alternatives. Use remaining literature searches "
                "if useful, even after exact-variant hits; otherwise finish. Do not repeat an identical call."
            )
        else:
            next_action_guidance = f"Resolve the explicit missing coverage before finish: {missing_coverage}."
        hypothesis_rows = []
        hypothesis_revision = None
        if hypotheses is not None:
            hypothesis_revision = hypotheses.revision
            hypothesis_rows = [
                {
                    "hypothesis_id": item.hypothesis_id,
                    "mechanism_id": item.mechanism_id,
                    "role": item.role,
                    "probability": item.probability,
                    "rationale": item.rationale,
                    "testable_predictions": item.testable_predictions,
                    "falsifiers": item.falsifiers,
                    "evidence_gaps": item.evidence_gaps,
                    "query_concepts": item.query_concepts,
                }
                for item in hypotheses.hypotheses
                if variant.source_row_id in item.variant_ids
            ]
        return {
            "stage": "evidence_acquisition",
            "round": round_index,
            "max_rounds": self.max_rounds_per_variant,
            "case_id": case.patient_id,
            "clinical_input": _minimal_clinical_input(case),
            "variant": variant.model_dump(mode="json"),
            "mechanism_hypothesis_revision": hypothesis_revision,
            "mechanism_hypotheses": hypothesis_rows,
            "hypothesis_use_policy": (
                "These are provisional search priors, not facts or answer labels. Preserve M_UNKNOWN; "
                "seek evidence that can support, challenge, or discriminate named hypotheses, and record "
                "the linked hypothesis_ids and expected discriminator on each directed call. Mandatory "
                "baseline source coverage still applies even when no hypothesis requests it."
            ),
            "normalized_variant_so_far": normalized,
            "fhir_store_inventory": inventory,
            "important_store_collections": [
                "guideline references",
                "patient observations",
                "AlphaGenome/Boltz/MD computational results when available",
            ],
            "required_evidence_coverage": {
                "missing": missing_coverage,
                "requirement": (
                    "Inspect every available guideline and computational collection. If retrieved PubMed "
                    "documents contain PMC full text, run code-as-search over it before finish."
                ),
            },
            "available_tools": AGENT_TOOL_CATALOG,
            "complete_call_ledger": call_ledger,
            "recent_tool_results": recent_results,
            "anti_repeat_rule": (
                "Do not call a one-shot provider again after a terminal result and do not re-search a FHIR "
                "category that succeeded. Exceptions: pubmed_eutils and pubmed_full_text_search permit at "
                "most 3 distinct, semantically refined calls each. Exact duplicate calls are always rejected."
            ),
            "literature_retry_policy": {
                "pubmed_eutils": {
                    "attempts_used": sum(
                        event.get("tool") == "pubmed_eutils" and not event.get("redundant_call_rejected")
                        for event in audit
                    ),
                    "max_attempts": 3,
                },
                "pubmed_full_text_search": {
                    "attempts_used": sum(
                        event.get("tool") == "pubmed_full_text_search" and not event.get("redundant_call_rejected")
                        for event in audit
                    ),
                    "max_attempts": 3,
                },
            },
            "literature_query_strategy": _pubmed_query_ladder(variant, normalized),
            "tried_tools": sorted(tried_tools),
            "untried_tools": untried_tools,
            "next_action_guidance": next_action_guidance,
            "rounds_remaining_including_this_one": rounds_remaining,
        }

    @staticmethod
    def _resolve_arguments(
        *,
        tool: str,
        arguments: dict[str, Any],
        variant: VariantContext,
        normalized: dict[str, Any],
    ) -> dict[str, Any]:
        resolved = dict(arguments)
        if tool == "fhir_evidence_store":
            resolved["category"] = _canonical_fhir_category(resolved.get("category"))
            resolved["query"] = str(resolved.get("query", ""))
            resolved["limit"] = max(1, min(int(resolved.get("limit", 20)), 50))
        elif tool == "ensembl_variant_recoder":
            resolved["hgvs_c"] = variant.hgvs_c or resolved.get("hgvs_c", "")
        elif tool == "vwf_domain_annotator":
            resolved["hgvs_p"] = variant.hgvs_p or resolved.get("hgvs_p", "")
        elif tool in {"gnomad_graphql", "open_cravat"}:
            for key in ("chrom", "pos", "ref", "alt"):
                if key in normalized:
                    resolved[key] = normalized[key]
        elif tool == "clingen_erepo":
            resolved["hgvs_c"] = variant.hgvs_c or resolved.get("hgvs_c", "")
            resolved["hgvsg"] = normalized.get("hgvsg") or resolved.get("hgvsg")
        elif tool == "pubmed_eutils":
            resolved["retmax"] = max(1, min(int(resolved.get("retmax", 5)), 10))
            resolved["include_full_text"] = True
            resolved["hgvs_c"] = variant.hgvs_c
            resolved["hgvs_p"] = variant.hgvs_p
            resolved["rsid"] = normalized.get("rsid")
            resolved["variant_aliases"] = _variant_search_terms(variant, normalized)
        elif tool == "pubmed_full_text_search":
            variant_terms = _variant_search_terms(variant, normalized)
            supplied_terms = [str(item) for item in resolved.get("terms", []) if item]
            resolved["variant_terms"] = variant_terms
            resolved["terms"] = list(dict.fromkeys(variant_terms + supplied_terms))
            resolved["max_excerpts"] = max(1, min(int(resolved.get("max_excerpts", 6)), 10))
            resolved.setdefault("context_before_chars", 600)
            resolved.setdefault("context_after_chars", 900)
            resolved.setdefault("variant_link_radius", 1500)
        return resolved

    @staticmethod
    def _deterministic_queue(
        variant: VariantContext,
        hypotheses: MechanismHypothesisSet | None = None,
    ) -> list[dict[str, Any]]:
        variant_terms = _variant_search_terms(variant, {})
        pubmed_query = '(VWF[Title/Abstract] OR "von Willebrand"[Title/Abstract])'
        if variant_terms:
            pubmed_query = (
                "(" + " OR ".join(f'"{term}"[Title/Abstract]' for term in variant_terms) + ") AND "
                + pubmed_query
            )
        protein_terms = [
            term
            for term in variant_terms
            if term == variant.hgvs_p or term == compact_missense(variant.hgvs_p or "")
        ]
        protein_query = (
            "(" + " OR ".join(f'"{term}"[Title/Abstract]' for term in protein_terms) + ") AND "
            '(VWF[Title/Abstract] OR "von Willebrand"[Title/Abstract])'
            if protein_terms
            else pubmed_query + " AND mutation[Title/Abstract]"
        )
        context_query = (
            '(VWF[Title/Abstract] OR "von Willebrand"[Title/Abstract]) AND '
            '(A1[Title/Abstract] OR A2[Title/Abstract] OR D3[Title/Abstract] OR '
            'GPIb[Title/Abstract] OR ristocetin[Title/Abstract]) AND '
            '(variant[Title/Abstract] OR mutation[Title/Abstract])'
        )
        linked_ids = [
            item.hypothesis_id
            for item in (hypotheses.hypotheses if hypotheses is not None else [])
            if variant.source_row_id in item.variant_ids
        ]
        discriminator = (
            "Find evidence that distinguishes the retained molecular mechanisms and their falsifiable predictions."
        )
        # Keep the pre-existing acquisition API valid for callers that do not
        # provide a hypothesis set.  In that mode every call is baseline
        # coverage; a directed goal without linked hypothesis IDs would violate
        # the strict AcquisitionDecision contract.
        directed_discriminate = "discriminate" if linked_ids else "baseline"
        directed_support = "support" if linked_ids else "baseline"
        directed_challenge = "challenge" if linked_ids else "baseline"
        directed_explanation = discriminator if linked_ids else None
        steps = [
            ("fhir_evidence_store", "search_evidence", {"category": "guideline", "query": ""}, [], "baseline", None),
            (
                "fhir_evidence_store",
                "search_evidence",
                {"category": "computational", "query": ""},
                linked_ids,
                directed_discriminate,
                directed_explanation,
            ),
            ("ensembl_variant_recoder", "normalize_variant", {"hgvs_c": variant.hgvs_c or ""}, [], "baseline", None),
            ("vwf_domain_annotator", "annotate_domain", {"hgvs_p": variant.hgvs_p or ""}, [], "baseline", None),
            ("gnomad_graphql", "population_frequency", {}, [], "baseline", None),
            ("open_cravat", "variant_annotation", {}, [], "baseline", None),
            ("clingen_erepo", "expert_classification", {}, [], "baseline", None),
            (
                "pubmed_eutils",
                "literature_search",
                {"query": pubmed_query, "retmax": 5},
                linked_ids,
                directed_support,
                directed_explanation,
            ),
            (
                "pubmed_eutils",
                "literature_search",
                {"query": protein_query, "retmax": 5},
                linked_ids,
                directed_challenge,
                directed_explanation,
            ),
            (
                "pubmed_eutils",
                "literature_search",
                {"query": context_query, "retmax": 5},
                linked_ids,
                directed_discriminate,
                directed_explanation,
            ),
            (
                "pubmed_full_text_search",
                "full_text_search",
                {"terms": variant_terms + ["function", "multimer", "ristocetin"], "max_excerpts": 6},
                linked_ids,
                directed_discriminate,
                directed_explanation,
            ),
        ]
        return [
            {
                "action": "call_tool",
                "tool": tool,
                "operation": operation,
                "arguments": arguments,
                "rationale": "Deterministic test/offline coverage plan; not an autonomous agent decision.",
                "hypothesis_ids": hypothesis_ids,
                "evidence_goal": evidence_goal,
                "expected_discriminator": expected_discriminator,
            }
            for tool, operation, arguments, hypothesis_ids, evidence_goal, expected_discriminator in steps
        ]


def _variant_search_terms(variant: VariantContext, normalized: dict[str, Any]) -> list[str]:
    protein = variant.hgvs_p
    terms = [item for item in (variant.hgvs_c, protein, normalized.get("rsid")) if item]
    if protein:
        terms.append(protein.removeprefix("p."))
        compact = compact_missense(protein)
        if compact:
            terms.append(compact)
    return list(dict.fromkeys(str(item) for item in terms if item))


def _pubmed_query_ladder(variant: VariantContext, normalized: dict[str, Any]) -> dict[str, Any]:
    aliases = _variant_search_terms(variant, normalized)
    exact_block = " OR ".join(f'"{term}"[Title/Abstract]' for term in aliases)
    gene_block = '(VWF[Title/Abstract] OR "von Willebrand"[Title/Abstract])'
    return {
        "attempt_1_exact_aliases": f"({exact_block}) AND {gene_block}" if exact_block else gene_block,
        "attempt_2_if_weak": (
            "Use protein-format aliases from variant_aliases with the same separate gene block; "
            "do not add bare VWF to the variant block."
        ),
        "attempt_3_if_still_weak": (
            '(VWF[Title/Abstract] OR "von Willebrand"[Title/Abstract]) AND '
            '(A1[Title/Abstract] OR GPIb[Title/Abstract] OR ristocetin[Title/Abstract]) AND '
            '(variant[Title/Abstract] OR mutation[Title/Abstract])'
        ),
        "quality_gate": (
            "A success with pub-query-variant-specific-hit-count=0 is a weak/generic search and should "
            "be refined while attempts remain. Attempt 3 is context-only if no exact variant hit exists."
        ),
    }


def summarize_fhir_bundle(bundle: FHIRBundle, *, max_text: int = 8000) -> list[dict[str, Any]]:
    summaries: list[dict[str, Any]] = []
    for resource in bundle.resources():
        resource_type = str(resource.get("resourceType", ""))
        resource_id = str(resource.get("id", ""))
        if resource_type == "Provenance":
            continue
        value: Any = resource.get("valueString")
        if value is None:
            value = (resource.get("valueQuantity") or {}).get("value")
        if value is None:
            value = resource.get("description") or resource.get("issue") or resource.get("conclusion")
        if isinstance(value, str) and len(value) > max_text:
            value = value[:max_text] + "...[truncated]"
        components = []
        measurements = []
        for component in resource.get("component", []):
            item = dict(component)
            is_measurement = any(
                str(coding.get("system", ""))
                .rstrip("/")
                .endswith("/CodeSystem/computational-measurement")
                for coding in (item.get("code") or {}).get("coding", [])
            )
            if is_measurement and isinstance(item.get("valueString"), str):
                try:
                    decoded = json.loads(item["valueString"])
                except (TypeError, ValueError):
                    decoded = None
                if isinstance(decoded, dict):
                    measurements.append({"code": item["code"].get("text"), **decoded})
                    continue  # the same data are exposed once, without an escaped JSON string
            for key, raw in list(item.items()):
                if isinstance(raw, str) and len(raw) > max_text:
                    item[key] = raw[:max_text] + "...[truncated]"
            components.append(item)
        metadata: dict[str, Any] = {}
        for extension in resource.get("extension", []):
            url = str(extension.get("url", ""))
            key = url.rsplit("/", 1)[-1] if url else "extension"
            extension_value = next(
                (raw for field, raw in extension.items() if field.startswith("value") and field != "valueString"),
                extension.get("valueString"),
            )
            if key == "pub-full-text":
                text_value = str(extension.get("valueString", "") or "")
                metadata["pub-full-text-available"] = bool(text_value.strip())
                metadata["pub-full-text-char-count"] = len(text_value)
                continue
            if isinstance(extension_value, str) and len(extension_value) > max_text:
                extension_value = extension_value[:max_text] + "...[truncated]"
            metadata[key] = extension_value
        notes: list[Any] = []
        for note in resource.get("note", []):
            raw_note = note.get("text") if isinstance(note, dict) else note
            if not isinstance(raw_note, str):
                continue
            try:
                decoded_note = json.loads(raw_note)
            except (TypeError, ValueError):
                decoded_note = (
                    raw_note[:max_text] + "...[truncated]"
                    if len(raw_note) > max_text
                    else raw_note
                )
            notes.append(decoded_note)
        summary = {
                "resource_id": f"{resource_type}/{resource_id}",
                "type": resource_type,
                "name": (resource.get("code") or {}).get("text") or resource.get("description"),
                "code": resource.get("code"),
                "value": value,
                "components": components,
                "content": resource.get("content", []),
                "metadata": metadata,
            }
        if measurements:
            summary["measurements"] = measurements
        if notes:
            summary["notes"] = notes
        summaries.append(summary)
    return summaries


def _minimal_clinical_input(case: PatientCase) -> dict[str, Any]:
    return {
        "age": case.clinical_context.age_text,
        "sex": case.clinical_context.sex,
        "symptoms": case.clinical_context.symptoms,
        "family_history": case.clinical_context.family_history,
        "comorbidity": case.clinical_context.comorbidity,
        "first_level": case.first_level.model_dump(mode="json"),
        "isth_bat": case.clinical_context.isth_bat.model_dump(mode="json"),
        "high_dose_ristocetin": case.clinical_context.high_dose_ristocetin.model_dump(mode="json"),
        "low_dose_ristocetin": case.clinical_context.low_dose_ristocetin.model_dump(mode="json"),
        "ddavp": case.clinical_context.ddavp.model_dump(mode="json"),
    }


def _copy_bundle(bundle: FHIRBundle) -> FHIRBundle:
    return FHIRBundle.model_validate(bundle.model_dump(mode="json"))


def _canonical_fhir_category(value: Any) -> str:
    raw = str(value or "all").strip().casefold()
    if raw in {"clinical", "guideline", "computational", "all"}:
        return raw
    matched = [name for name in ("clinical", "guideline", "computational", "all") if name in raw]
    if len(matched) == 1:
        return matched[0]
    # A model occasionally copied the human-readable enum placeholder literally.
    # Treat a multi-category spelling as the documented broad search, while
    # preserving the original arguments in the audit record.
    if len(matched) > 1:
        return "all"
    return "all"


def _merge_bundle(target: FHIRBundle, source: FHIRBundle) -> None:
    existing = {
        (entry.get("resource", {}).get("resourceType"), entry.get("resource", {}).get("id"))
        for entry in target.entry
    }
    for entry in source.entry:
        resource = entry.get("resource", {})
        key = (resource.get("resourceType"), resource.get("id"))
        if key not in existing:
            target.entry.append(entry)
            existing.add(key)


def _resource_refs(bundle: FHIRBundle) -> set[str]:
    return {
        f"{resource.get('resourceType')}/{resource.get('id')}"
        for resource in bundle.resources()
        if resource.get("resourceType") not in {"Provenance", "OperationOutcome"} and resource.get("id")
    }


def _seen_refs_from_audit(audit: list[dict[str, Any]]) -> set[str]:
    refs: set[str] = set()
    for event in audit:
        raw_bundle = event.get("tool_output_bundle")
        if isinstance(raw_bundle, dict):
            refs.update(_resource_refs(FHIRBundle.model_validate(raw_bundle)))
    return refs


def _missing_required_coverage(
    bundle: FHIRBundle,
    seen_refs: set[str],
    audit: list[dict[str, Any]],
) -> list[str]:
    computational: set[str] = set()
    guidelines: set[str] = set()
    for resource in bundle.resources():
        resource_type = str(resource.get("resourceType", ""))
        ref = f"{resource_type}/{resource.get('id')}"
        name = str((resource.get("code") or {}).get("text", "")).casefold()
        description = str(resource.get("description", "")).casefold()
        if resource_type == "Observation" and "computational" in name:
            computational.add(ref)
        if resource_type == "DocumentReference" and any(
            term in description for term in ("guideline", "reference range", "isth-bat")
        ):
            guidelines.add(ref)
    missing: list[str] = []
    if computational - seen_refs:
        missing.append("computational")
    if guidelines - seen_refs:
        missing.append("guideline")
    pubmed_attempts = sum(
        event.get("tool") == "pubmed_eutils" and not event.get("redundant_call_rejected")
        for event in audit
    )
    pubmed_documents = [
        resource
        for resource in bundle.resources("DocumentReference")
        if str(resource.get("id", "")).startswith("pubmed-")
    ]
    variant_specific_pubmed = any(
        any(
            "pub-variant-specific" in str(extension.get("url", ""))
            and extension.get("valueBoolean") is True
            for extension in resource.get("extension", [])
        )
        for resource in pubmed_documents
    )
    if pubmed_attempts and not variant_specific_pubmed and pubmed_attempts < MAX_AGENT_REFINEMENTS["pubmed_eutils"]:
        missing.append("refine_weak_pubmed_query_zero_variant_specific_hits")
    full_text_available = any(
        any(
            "pub-full-text" in str(extension.get("url", ""))
            and bool(str(extension.get("valueString", "") or "").strip())
            for extension in resource.get("extension", [])
        )
        for resource in bundle.resources("DocumentReference")
    )
    full_text_attempts = sum(
        event.get("tool") == "pubmed_full_text_search" and not event.get("redundant_call_rejected")
        for event in audit
    )
    full_text_succeeded = any(
        event.get("tool") == "pubmed_full_text_search" and event.get("tool_status") == "success"
        for event in audit
    )
    if (
        full_text_available
        and not full_text_succeeded
        and full_text_attempts < MAX_AGENT_REFINEMENTS["pubmed_full_text_search"]
    ):
        missing.append("available_pubmed_full_text_code_search")
    return missing


def _duplicate_response(tool: str, operation: str, reason: str) -> ToolResponse:
    from .tools.fhir import operation_outcome

    return ToolResponse(
        tool=tool,
        operation=operation,
        status="not_found",
        output=FHIRBundle.of([operation_outcome("warning", "duplicate", reason)]),
        diagnostics=[reason],
    )


def _invalid_tool_response(tool: str, operation: str) -> ToolResponse:
    from .tools.fhir import operation_outcome

    return ToolResponse(
        tool=tool,
        operation=operation,
        status="error",
        output=FHIRBundle.of([operation_outcome("error", "not-allowed", f"Tool {tool!r} is not exposed to the agent")]),
        diagnostics=[f"Tool {tool!r} is not exposed to the agent"],
    )
