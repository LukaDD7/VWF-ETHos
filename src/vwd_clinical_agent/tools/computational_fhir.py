from __future__ import annotations

import json
from typing import Any, Iterable

from ..schemas import EvidenceItem, VariantContext
from .fhir import (
    CodeableConcept,
    FHIRBundle,
    FHIRResource,
    Reference,
    observation,
    operation_outcome,
    provenance,
    stable_id,
    utc_now,
)


SOURCE_CATEGORIES = {
    "alphagenome": {
        "alphagenome_full_profile",
        "alphagenome_existing_panel",
    },
    "boltz": {
        "boltz2_type1_panel",
        "boltz2_functional_panel",
        "boltz_mechanism_classifier",
    },
    "md": {
        "md_type1_panel",
        "md_targeted_panel",
    },
}

COMPUTATIONAL_MEASUREMENT_SYSTEM = (
    "https://vwf-ethos.org/CodeSystem/computational-measurement"
)


class ComputationalPanelFHIRProvider:
    """Wrap local computational results in FHIR request/response resources."""

    name = "computational_panel_fhir"
    version = "v1"

    def collect(
        self,
        *,
        patient_id: str,
        variant: VariantContext,
        items: Iterable[EvidenceItem],
        statuses: dict[str, Any],
    ) -> FHIRBundle:
        item_list = list(items)
        resources: list[FHIRResource] = []
        for category, allowed_sources in SOURCE_CATEGORIES.items():
            request = self._service_request(patient_id, variant, category)
            resources.append(request)
            category_items = [item for item in item_list if item.source in allowed_sources]
            if category_items:
                for item in category_items:
                    result = self._evidence_observation(
                        patient_id,
                        variant,
                        category,
                        item,
                        request_id=request.id,
                    )
                    resources.append(result)
                    resources.append(
                        provenance(
                            resource_id=f"Observation/{result.id}",
                            tool_name=item.source,
                            endpoint=f"local://{category}",
                            request_payload={
                                "patient_id": patient_id,
                                "variant_id": variant.source_row_id,
                                "hgvs_c": variant.hgvs_c,
                                "hgvs_p": variant.hgvs_p,
                            },
                            response_payload=item.model_dump(mode="json"),
                            occurred=utc_now(),
                        )
                    )
            else:
                status = str(statuses.get(category, "not_available"))
                resources.append(
                    operation_outcome(
                        "warning",
                        "not-available",
                        f"{category} result unavailable for {variant.source_row_id}: {status}",
                    )
                )
        return FHIRBundle.of(resources)

    @staticmethod
    def _service_request(
        patient_id: str,
        variant: VariantContext,
        category: str,
    ) -> FHIRResource:
        return FHIRResource(
            resourceType="ServiceRequest",
            id=stable_id("computational-request", patient_id, variant.source_row_id, category),
            status="completed",
            intent="order",
            code=CodeableConcept(text=f"{category} computational analysis"),
            subject=Reference(reference=f"Patient/{patient_id}"),
            extension=[
                {
                    "url": "https://vwf-ethos.org/StructureDefinition/variant-context",
                    "valueString": variant.hgvs_c or variant.hgvs_p or variant.source_row_id,
                }
            ],
        )

    @staticmethod
    def _evidence_observation(
        patient_id: str,
        variant: VariantContext,
        category: str,
        item: EvidenceItem,
        *,
        request_id: str,
    ) -> FHIRResource:
        components = [
            {"code": {"text": "query"}, "valueString": item.query},
            {"code": {"text": "source_version"}, "valueString": item.source_version},
            {"code": {"text": "evidence_level"}, "valueString": item.evidence_level},
            {"code": {"text": "supports"}, "valueString": "|".join(item.supports)},
            {"code": {"text": "refutes"}, "valueString": "|".join(item.refutes)},
            {"code": {"text": "limitations"}, "valueString": "|".join(item.limitations)},
            {"code": {"text": "raw_excerpt_locator"}, "valueString": item.raw_excerpt_locator or ""},
        ]
        if item.confidence is not None:
            components.append(
                {"code": {"text": "confidence"}, "valueQuantity": {"value": item.confidence}}
            )
        payload = item.computational_payload
        if payload:
            components.extend(
                [
                    {
                        "code": {"text": "computational-payload-schema"},
                        "valueString": str(payload.get("schema", "")),
                    },
                    {
                        "code": {"text": "computational-evidence-scope"},
                        "valueString": str(payload.get("scope", "")),
                    },
                    {
                        "code": {"text": "batch-statistics-included"},
                        "valueBoolean": bool(payload.get("batch_statistics_included", False)),
                    },
                ]
            )
            semantics_source = payload.get("official_semantics_source")
            if payload.get("prediction_provenance"):
                components.append({"code": {"text": "prediction-provenance"},
                                   "valueString": json.dumps(payload["prediction_provenance"], ensure_ascii=False)})
            if semantics_source:
                components.append(
                    {
                        "code": {"text": "official-semantics-source"},
                        "valueUrl": str(semantics_source),
                    }
                )
            for measurement in payload.get("measurements", []):
                if not isinstance(measurement, dict):
                    continue
                code = str(measurement.get("code") or "computational.measurement")
                components.append(
                    {
                        "code": {
                            "coding": [
                                {
                                    "system": COMPUTATIONAL_MEASUREMENT_SYSTEM,
                                    "code": code,
                                    "display": code.replace(".", " "),
                                }
                            ],
                            "text": code,
                        },
                        "valueString": json.dumps(
                            {key: value for key, value in measurement.items() if key != "code"},
                            ensure_ascii=False,
                            sort_keys=True,
                            separators=(",", ":"),
                        ),
                    }
                )
            for excluded in payload.get("excluded_layers", []):
                if not isinstance(excluded, dict):
                    continue
                code = str(excluded.get("code") or "computational.excluded")
                components.append(
                    {
                        "code": {
                            "coding": [
                                {
                                    "system": COMPUTATIONAL_MEASUREMENT_SYSTEM,
                                    "code": code,
                                    "display": f"Excluded {code}",
                                }
                            ],
                            "text": f"excluded:{code}",
                        },
                        "valueString": json.dumps(excluded, ensure_ascii=False, sort_keys=True),
                    }
                )
        return observation(
            observation_id=stable_id(
                "computational-result",
                patient_id,
                variant.source_row_id,
                category,
                item.source,
            ),
            patient_id=patient_id,
            display=f"{category} computational result",
            value=item.conclusion,
            based_on=[f"ServiceRequest/{request_id}"],
            components=components,
        )
