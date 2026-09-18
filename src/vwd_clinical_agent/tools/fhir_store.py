from __future__ import annotations

import json
from typing import Any

from .base import BaseBiomedicalTool, ToolRequest
from .fhir import FHIRResource, operation_outcome


class FHIREvidenceStoreSearchTool(BaseBiomedicalTool):
    """Search already available patient, model, and reference FHIR resources."""

    name = "fhir_evidence_store"
    version = "case-bundle-search-v1"
    endpoint = "local://case-fhir-evidence-store"

    def run(self, request: ToolRequest) -> tuple[list[FHIRResource], str]:
        query = str(request.parameters.get("query", "")).strip().casefold()
        category = str(request.parameters.get("category", "all")).strip().casefold()
        limit = max(1, min(int(request.parameters.get("limit", 20)), 50))
        terms = [term for term in query.split() if term]
        matches: list[FHIRResource] = []
        for raw in request.input.resources():
            if raw.get("resourceType") == "Provenance":
                continue
            if not _category_matches(raw, category):
                continue
            haystack = json.dumps(raw, ensure_ascii=False, default=str).casefold()
            # Code-as-search queries are discovery queries. OR semantics avoids
            # requiring a guideline, clinical observation, and model resource to
            # each contain every mixed query token.
            if terms and not any(term in haystack for term in terms):
                continue
            matches.append(FHIRResource.model_validate(raw))
            if len(matches) >= limit:
                break
        if not matches:
            return [
                operation_outcome(
                    "information",
                    "not-found",
                    f"No FHIR evidence matched category={category!r}, query={query!r}",
                )
            ], "not_found"
        return matches, "success"


def _category_matches(resource: dict[str, Any], category: str) -> bool:
    if category in {"", "all"}:
        return True
    resource_type = str(resource.get("resourceType", "")).casefold()
    code = str((resource.get("code") or {}).get("text", "")).casefold()
    description = str(resource.get("description", "")).casefold()
    if category in {"computational", "model", "ai"}:
        return resource_type == "observation" and "computational" in code
    if category in {"guideline", "reference", "references"}:
        reference_kinds = {ext.get("valueString") for ext in resource.get("extension", [])
                           if str(ext.get("url", "")).endswith("/reference-kind")}
        return resource_type == "documentreference" and (bool(reference_kinds & {"guideline", "assay_dictionary"}) or any(
            term in description for term in ("guideline", "reference range", "isth-bat")))
    if category in {"clinical", "patient"}:
        return resource_type in {"patient", "observation"} and "computational" not in code
    if category in {"literature", "publication"}:
        return resource_type == "documentreference" and "guideline" not in description
    return category in resource_type or category in code or category in description
