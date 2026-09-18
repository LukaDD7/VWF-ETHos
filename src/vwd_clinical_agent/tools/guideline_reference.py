from __future__ import annotations

from .fhir import FHIRBundle, FHIRResource, Reference, stable_id


VWD_DIAGNOSIS_GUIDELINE_URL = "https://pmc.ncbi.nlm.nih.gov/articles/PMC7805340/"
ISTH_BAT_REFERENCE_URL = "https://pmc.ncbi.nlm.nih.gov/articles/PMC4251588/"


def interpretation_reference_bundle(patient_id: str) -> FHIRBundle:
    """Versioned, non-case-specific references available to the agents.

    These resources contain general interpretation rules, never retrospective
    case labels. Keeping them in FHIR makes the exact knowledge supplied to an
    agent queryable and auditable.
    """

    diagnosis = FHIRResource(
        resourceType="DocumentReference",
        id=stable_id("guideline", "ash-isth-nhf-wfh-vwd-diagnosis-2021"),
        status="current",
        subject=Reference(reference=f"Patient/{patient_id}"),
        description=(
            "ASH/ISTH/NHF/WFH 2021 VWD diagnosis guideline, recommendation-level summary. "
            "Recommendation 8: use a platelet-dependent VWF activity/VWF:Ag ratio cutoff below "
            "0.7 rather than below 0.5 to confirm a qualitative type 2 pattern in patients with "
            "an abnormal initial screen; this does not itself distinguish 2A, 2B, and 2M. "
            "Recommendation 9: either VWF multimer analysis or VWF:CB/VWF:Ag may be used for "
            "additional type 2 evaluation. Recommendation 10: for patients already suspected of "
            "2A or 2B, targeted genetic testing is suggested over low-dose RIPA. The evidence-to-"
            "decision discussion notes that RIPA is not standardized and that 0.5 mg/mL and 0.25 "
            "mg/mL have both been proposed as low ristocetin concentrations for a positive test. "
            "Those values are reagent concentrations, not response reference ranges. The guideline "
            "discusses thrombocytopenia severity as associated with bleeding in established type 2B; "
            "it does not define platelet count below 150 x10^9/L as a diagnostic subtype cutoff."
        ),
        content=[
            {
                "attachment": {
                    "url": VWD_DIAGNOSIS_GUIDELINE_URL,
                    "title": "ASH ISTH NHF WFH 2021 guidelines on the diagnosis of von Willebrand disease",
                }
            }
        ],
        extension=[
            {"url": "https://vwf-ethos.org/StructureDefinition/reference-kind", "valueString": "guideline"},
            {"url": "https://vwf-ethos.org/StructureDefinition/reference-version", "valueString": "2021"},
            {"url": "https://vwf-ethos.org/StructureDefinition/recommendation-8", "valueString": "Activity/antigen ratio <0.7 is preferred to <0.5 for confirming a qualitative type 2 pattern after an abnormal screen; it is not a subtype discriminator."},
            {"url": "https://vwf-ethos.org/StructureDefinition/recommendation-9", "valueString": "Use VWF multimer analysis or VWF:CB/VWF:Ag for additional type 2 evaluation."},
            {"url": "https://vwf-ethos.org/StructureDefinition/recommendation-10", "valueString": "For suspected type 2A or 2B, targeted genetic testing is suggested over low-dose RIPA."},
            {"url": "https://vwf-ethos.org/StructureDefinition/ristocetin-methodology-note", "valueString": "RIPA is not standardized; 0.5 mg/mL and 0.25 mg/mL are examples of proposed reagent concentrations, not aggregation-response cutoffs."},
            {"url": "https://vwf-ethos.org/StructureDefinition/thrombocytopenia-context", "valueString": "In established type 2B, degree of thrombocytopenia is associated with bleeding risk; no platelet-count diagnostic cutoff assigns type 2B."},
        ],
    )
    bat = FHIRResource(
        resourceType="DocumentReference",
        id=stable_id("reference", "isth-bat-normal-range-2014"),
        status="current",
        subject=Reference(reference=f"Patient/{patient_id}"),
        description=(
            "ISTH-BAT reference ranges from the Merging Project: normal total scores were 0-3 "
            "for adult males, 0-5 for adult females, and 0-2 for children; therefore abnormal "
            "cutoffs were >=4, >=6, and >=3, respectively. A supplied total score must not be "
            "recalculated without item-level responses, and BAT documents bleeding phenotype "
            "rather than assigning a VWD subtype."
        ),
        content=[
            {
                "attachment": {
                    "url": ISTH_BAT_REFERENCE_URL,
                    "title": "Normal range of bleeding scores for the ISTH-BAT",
                }
            }
        ],
        extension=[
            {"url": "https://vwf-ethos.org/StructureDefinition/reference-kind", "valueString": "guideline"},
            {"url": "https://vwf-ethos.org/StructureDefinition/reference-version", "valueString": "2014"},
        ],
    )
    assay_dictionary = FHIRResource(
        resourceType="DocumentReference",
        id=stable_id("reference", "rist-assay-header-semantics-20260904"),
        status="current",
        subject=Reference(reference=f"Patient/{patient_id}"),
        description=(
            "VWF assay header semantics supplied by the clinician via screenshots, not new patient data. "
            "The routine rist platelet aggregation column labels a reference interval of 55–90; "
            "the distinct low-concentration rist column labels reagent concentration 0.5 mg/mL. "
            "The latter is a concentration, not a response unit or response cutoff. Some response cells "
            "use percent formatting. The routine column's 55–90 interval does not apply to the "
            "low-concentration column. These headers do not establish the actual routine reagent dose, "
            "instrument, response endpoint or a low-dose response reference interval. "
            "This dictionary does not assign screenshot rows to a current patient and does not override "
            "a patient's source cell unit or number format. No screenshot diagnoses or patient values are supplied."
        ),
        extension=[{"url": "https://vwf-ethos.org/StructureDefinition/reference-kind", "valueString": "assay_dictionary"},
                   {"url": "https://vwf-ethos.org/StructureDefinition/reference-version", "valueString": "clinician-header-2026-09-04"}],
    )
    return FHIRBundle.of([diagnosis, bat, assay_dictionary])
