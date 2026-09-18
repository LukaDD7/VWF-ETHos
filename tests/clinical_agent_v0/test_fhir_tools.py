from __future__ import annotations

from pathlib import Path
import sys

import pytest


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.vwd_clinical_agent.tools.fhir import FHIRBundle
from src.vwd_clinical_agent.tools.base import ToolRequest
from src.vwd_clinical_agent.tools.matrix import EvidenceToolMatrix
from src.vwd_clinical_agent.tools.second_level import SecondLevelFHIRStore, SecondLevelRecord
from src.vwd_clinical_agent.tools.online import GnomADProvider, PubMedSearchProvider
from src.vwd_clinical_agent.tools.fhir import FHIRBundle, observation
from src.vwd_clinical_agent.evidence_analysis import analyze_evidence_conflicts
from src.vwd_clinical_agent.run_archive import RunArchive
from src.vwd_clinical_agent.tools.full_text import PubMedFullTextSearchTool
from src.vwd_clinical_agent.tools.mechanism import MechanismClassifierTool
from src.vwd_clinical_agent.tools.variant_context import VWFDomainAnnotator
from src.vwd_clinical_agent.subtype_tendency import infer_subtype_tendency
from src.vwd_clinical_agent.azure import AzureOpenAIProvider, DeterministicLLMProvider
from src.vwd_clinical_agent.schemas import EvidenceItem, utc_now
from src.vwd_clinical_agent.graph import build_workflow
from src.vwd_clinical_agent.workbook import LocalWorkbookProvider


def test_online_component_preserves_fhir_value_types() -> None:
    from src.vwd_clinical_agent.tools.online import _component

    assert _component("score", 0.7)["valueQuantity"] == {"value": 0.7}
    assert _component("available", False)["valueBoolean"] is False
    assert "dataAbsentReason" in _component("expert_panel", None)
    assert "valueQuantity" not in _component("version", {"version": "v1"})
    assert _component("version", {"version": "v1"})["valueString"] == '{"version": "v1"}'


@pytest.mark.parametrize(
    ("xml", "expected"),
    [
        ("<article><front><abstract>Abstract only</abstract></front></article>", None),
        ("<article><front>Author</front><body><p>Actual results</p></body><back>References</back></article>", "Actual results"),
        ("not xml", None),
    ],
)
def test_pmc_full_text_requires_article_body(monkeypatch, xml, expected) -> None:
    provider = PubMedSearchProvider()
    monkeypatch.setattr(provider, "request_json", lambda *args, **kwargs: (200, {"raw": xml}, 0))
    assert provider._efetch_pmc_full_text("5649964") == expected


def test_second_level_rejects_action_outside_fhir_space() -> None:
    store = SecondLevelFHIRStore.from_actions("CASE_TEST", ["RIPA"])
    with pytest.raises(ValueError):
        store.record_observation(SecondLevelRecord(action="NEW_UNAPPROVED_TEST", value=1.0))


def test_observation_requires_service_request() -> None:
    store = SecondLevelFHIRStore("CASE_TEST")
    with pytest.raises(ValueError, match="No ServiceRequest"):
        store.record_observation(SecondLevelRecord(action="RIPA", value=1.0))


def test_real_observation_enables_final_report() -> None:
    store = SecondLevelFHIRStore.from_actions("CASE_TEST", ["RIPA", "VWF_MULTIMER"])
    store.record_observation(
        SecondLevelRecord(action="RIPA", value=0.8, unit="ratio", operator="lab", method="platelet-rich plasma")
    )
    store.mark_unavailable("VWF_MULTIMER", "not available at institution")
    report = store.finalize("RIPA observed; multimer unavailable and not imputed.")
    assert report.status == "final"
    assert store.is_final()
    assert len(store.bundle.resources("Observation")) == 1
    assert len(store.bundle.resources("Task")) == 1


def test_evidence_matrix_blocks_without_second_level_report() -> None:
    matrix = EvidenceToolMatrix()
    result = matrix.run(
        patient_id="CASE_TEST",
        variant_id="CASE_TEST",
        hgvs_c="NM_000552.5:c.4499C>T",
        hgvs_p="p.Ala1500Val",
        second_level_bundle=FHIRBundle(),
    )
    assert result.authorized is False
    assert result.bundle.resources("OperationOutcome")[0]["issue"][0]["code"] == "business-rule"
    assert result.calls == []


def test_graph_auto_environment_marks_tests_unavailable_and_continues() -> None:
    cases, _ = LocalWorkbookProvider(ROOT / "data/clinical_agent_pilot/vwd_agentic_workflow_deidentified_v3.xlsx").load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_001")
    graph = build_workflow(DeterministicLLMProvider())
    result = graph.invoke(
        {
            "run_id": "auto-env-test",
            "case": case,
            "mode": "retrospective",
            "trace": [],
            "provider_calls": [],
            "second_level_environment": "auto_unavailable",
        }
    )
    assert result["second_level_status"] == "not_observed"
    assert result.get("second_level_bundle") is None
    assert all(action.action_code == "EXPERT_REVIEW" for action in result["recommended_actions"])
    assert result["status"] == "completed"


def test_input_stage_does_not_assign_subtype_from_first_level_rules() -> None:
    cases, _ = LocalWorkbookProvider(ROOT / "data/clinical_agent_pilot/vwd_agentic_workflow_deidentified_v3.xlsx").load_cases()
    case = next(item for item in cases if item.source_lookup_id == "CASE_001")
    graph = build_workflow(DeterministicLLMProvider())
    result = graph.invoke(
        {
            "run_id": "gene-first-test",
            "case": case,
            "mode": "retrospective",
            "trace": [],
            "provider_calls": [],
            "second_level_environment": "auto_unavailable",
        }
    )
    assert result["pre_genetic_hypotheses"] == []
    assert result["candidate_subtypes"] == []
    assert result["input_preparation_audit"]["subtype_rules_applied"] == 0


def test_code_as_search_policy_rejects_unapproved_operation() -> None:
    matrix = EvidenceToolMatrix()
    response = matrix.registry.invoke(
        "local_clingen_snapshot",
        ToolRequest(
            operation="arbitrary_prompt_tool_call",
            patient_id="CASE_TEST",
            variant_id="CASE_TEST",
            parameters={"path": "unused", "hgvs_c": "c.1A>T"},
        ),
    )
    assert response.status == "error"
    assert "not allowed" in response.diagnostics[0]


def test_mechanism_classifier_emits_fhir_evidence_without_label_leak(tmp_path) -> None:
    import pandas as pd

    matrix_path = tmp_path / "mechanism.csv"
    pd.DataFrame(
        [
            {
                "aa_change": "A1500V",
                "hgvs_c": "c.4499C>T",
                "protein_pos": 1500,
                "ref_aa": "A",
                "alt_aa": "V",
                "domain": "A2",
                "ag_rna_delta": -3.0,
                "ag_splice_delta": 0.1,
                "true_label": "2A",
            }
        ]
    ).to_csv(matrix_path, index=False)
    tool = MechanismClassifierTool()
    response = tool.invoke(
        ToolRequest(
            operation="predict_subtype",
            patient_id="CASE_TEST",
            variant_id="CASE_TEST",
            parameters={
                "matrix_path": matrix_path,
                "classifier_path": ROOT / "scripts/agentic_vwf_classifier.py",
                "hgvs_c": "NM_000552.5:c.4499C>T",
                "hgvs_p": "p.Ala1500Val",
            },
        )
    )
    assert response.status == "success"
    observations = response.output.resources("Observation")
    assert observations[0]["valueString"] in {"2A", "2B", "2M", "2N", "uncertain"}
    components = {(item["code"]["text"]): item for item in observations[0]["component"]}
    assert components["matched_variant"]["valueString"] == "A1500V"
    assert components["clinical_override"]["valueBoolean"] is False
    provenance = response.output.resources("Provenance")
    assert provenance[0]["target"][0]["reference"] == "Observation/" + observations[0]["id"]


def test_pubmed_efetch_xml_parser_extracts_abstract_and_doi() -> None:
    xml = """
    <PubmedArticleSet>
      <PubmedArticle>
        <MedlineCitation>
          <PMID>12345678</PMID>
          <Article>
            <Journal><Title>Journal of VWF Research</Title></Journal>
            <ArticleTitle>Test VWF article</ArticleTitle>
            <Abstract>
              <AbstractText Label="BACKGROUND">VWF background.</AbstractText>
              <AbstractText Label="RESULTS">VWF result.</AbstractText>
            </Abstract>
          </Article>
        </MedlineCitation>
        <PubmedData>
          <ArticleIdList><ArticleId IdType="doi">10.1000/test</ArticleId></ArticleIdList>
        </PubmedData>
      </PubmedArticle>
    </PubmedArticleSet>
    """
    provider = PubMedSearchProvider()
    articles = provider._parse_efetch_xml(xml)
    assert len(articles) == 1
    assert articles[0]["pmid"] == "12345678"
    assert articles[0]["title"] == "Test VWF article"
    assert "BACKGROUND: VWF background." in articles[0]["abstract"]
    assert articles[0]["doi"] == "10.1000/test"


def test_gnomad_variant_not_found_is_not_an_execution_error(monkeypatch) -> None:
    provider = GnomADProvider()
    monkeypatch.setattr(
        provider,
        "request_json",
        lambda *args, **kwargs: (
            200,
            {"errors": [{"message": "Variant not found"}], "data": {"variant": None}},
            0,
        ),
    )
    response = provider.invoke(
        ToolRequest(
            operation="population_frequency",
            patient_id="CASE_TEST",
            variant_id="CASE_TEST",
            parameters={"chrom": "chr12", "pos": 6019472, "ref": "C", "alt": "T"},
        )
    )
    assert response.status == "not_found"
    assert response.diagnostics == []


def test_azure_uses_large_configured_budget_and_rejects_truncation_without_retry(monkeypatch) -> None:
    calls: list[dict] = []

    class Response:
        status_code = 200
        text = ""

        @staticmethod
        def json() -> dict:
            return {
                "choices": [
                    {"finish_reason": "length", "message": {"content": '{"summary":"cut'}}
                ]
            }

    def fake_post(*args, **kwargs):
        calls.append(kwargs["json"])
        return Response()

    monkeypatch.setattr("src.vwd_clinical_agent.azure.httpx.post", fake_post)
    provider = AzureOpenAIProvider(
        endpoint="https://example.openai.azure.com",
        api_key="test",
        deployment="gpt-test",
        max_completion_tokens=8192,
    )
    with pytest.raises(ValueError, match="no automatic paid retry"):
        provider.complete_json("system", "{}")
    assert len(calls) == 1
    assert calls[0]["max_completion_tokens"] == 8192


def test_conflict_analyzer_detects_classification_frequency_conflict() -> None:
    bundle = FHIRBundle.of(
        [
            observation(observation_id="clinvar", patient_id="CASE_TEST", display="ClinVar clinical significance", value="Pathogenic"),
            observation(observation_id="gnomad", patient_id="CASE_TEST", display="gnomAD exome allele frequency", value=0.02),
        ]
    )
    result = analyze_evidence_conflicts(fhir_bundle=bundle, second_level_status="not_available", candidate_subtypes=["type_2_candidate"])
    conflicts = {conflict.conflict_id for conflict in result["evidence_conflicts"]}
    assert "classification_vs_population_frequency" in conflicts
    assert "type2_discriminator_unavailable" in conflicts


def test_conflict_analyzer_reports_missing_evidence_without_hard_conflict() -> None:
    bundle = FHIRBundle.of(
        [
            observation(observation_id="clinvar", patient_id="CASE_TEST", display="ClinVar clinical significance", value="Uncertain significance"),
            observation(observation_id="gnomad", patient_id="CASE_TEST", display="gnomAD exome allele frequency", value=0.00001),
        ]
    )
    result = analyze_evidence_conflicts(fhir_bundle=bundle, second_level_status="observed", candidate_subtypes=["type_1_candidate_provisional"])
    assert result["evidence_conflicts"]
    assert result["evidence_conflicts"][0].conflict_type == "insufficient_evidence"


def test_run_archive_writes_complete_case_artifacts() -> None:
    import tempfile

    with tempfile.TemporaryDirectory() as temp_dir:
        _run_archive_assertions(temp_dir)


def _run_archive_assertions(tmp_path: str) -> None:
    from pathlib import Path

    tmp_path = Path(tmp_path)
    archive = RunArchive("run-test", tmp_path)
    archive.write_debug_event("CASE_TEST", {"type": "task", "payload": {"name": "load_case"}})
    archive.write_state_history("CASE_TEST", [{"checkpoint_id": "1", "values": {"status": "running"}}])
    archive.write_final_state("CASE_TEST", {"status": "completed"})
    archive.write_report(
        "CASE_TEST",
        {
            "confidence": "low",
            "abstention": True,
            "expert_review_required": True,
            "opinion": "test",
            "candidate_subtypes": ["type_2_candidate"],
            "supporting_evidence": ["Observation/test"],
            "computational_assessments": [
                {
                    "source_name": "md computational result",
                    "evidence_ref": "Observation/md",
                    "signal_assessment": "context_only",
                    "confidence": "low",
                    "observed_result": "md.test case rmsd=2.0 nm",
                    "reference_comparison": "matched WT rmsd=1.0 nm; case-minus-WT=1.0 nm",
                    "mechanism_interpretation": "Higher RMSD may indicate greater mobility but is not a functional assay.",
                }
            ],
                "md_layer_assessments": [
                    {
                        "evidence_ref": "Observation/md",
                        "measurement_code": "md.test",
                    "status": "available",
                    "comparison_kind": "case_vs_matched_wt",
                    "case_value": {"rmsd_nm": 2.0},
                    "reference_value": {"rmsd_nm": 1.0},
                    "observed_difference": {"rmsd_nm": 1.0},
                    "physical_meaning": "Backbone deviation after alignment.",
                    "mechanism_interpretation": "Greater deviation may indicate increased mobility.",
                    "mechanism_contribution": "context_only",
                    "confidence": "low",
                }
            ],
            "missing_information": ["RIPA"],
            "limitations": ["Second level unavailable"],
        },
    )
    case_dir = tmp_path / "run-test" / "cases" / "CASE_TEST"
    assert (case_dir / "debug_trace.jsonl").exists()
    assert (case_dir / "state_history.jsonl").exists()
    assert (case_dir / "final_state.json").exists()
    assert (case_dir / "final_report.json").exists()
    assert (case_dir / "final_report.md").exists()
    report = (case_dir / "final_report.md").read_text()
    assert "**Observed data**" in report
    assert "| `rmsd_nm` | 2 | 1 | 1 |" in report
    assert "**Mechanistic interpretation (hypothesis):**" in report
    assert report.count("Mechanistic interpretation (hypothesis)") == 1
    assert "## Evidence references" in report


def test_full_text_search_extracts_diverse_clinical_excerpts() -> None:
    tool = PubMedFullTextSearchTool()
    text = "Ristocetin induced platelet aggregation was abnormal. Multimer analysis showed loss of high molecular weight bands. DDAVP response was partial."
    excerpts = tool._extract_excerpts(
        text,
        ["ristocetin", "RIPA", "multimer", "DDAVP"],
        4,
        variant_terms=["p.Test1316Test"],
        context_before_chars=20,
        context_after_chars=30,
        variant_link_radius=100,
    )
    terms = {excerpt["term"].casefold() for excerpt in excerpts}
    assert {"ristocetin", "multimer", "ddavp"}.issubset(terms)
    assert all(len(excerpt["text"]) > 20 for excerpt in excerpts)


def test_full_text_context_is_variant_linked_and_bounded() -> None:
    tool = PubMedFullTextSearchTool()
    filler = "Background text. " * 80
    text = (
        f"{filler} p.Val1316Met causes enhanced RIPA and reduced high-molecular-weight multimers. "
        f"{filler}"
    )
    excerpts = tool._extract_excerpts(
        text,
        ["RIPA", "multimer"],
        2,
        variant_terms=["p.Val1316Met"],
        context_before_chars=80,
        context_after_chars=120,
        variant_link_radius=200,
    )
    assert excerpts
    assert all(excerpt["variant_linked"] for excerpt in excerpts)
    assert all(excerpt["nearest_variant_term"] == "p.Val1316Met" for excerpt in excerpts)
    assert all(100 <= len(excerpt["text"]) <= 500 for excerpt in excerpts)


def test_full_text_context_rejects_distant_generic_keyword() -> None:
    tool = PubMedFullTextSearchTool()
    text = "p.Val1316Met is described at the start. " + ("Unrelated background. " * 200) + "Multimers are discussed generically."
    excerpts = tool._extract_excerpts(
        text,
        ["multimer"],
        1,
        variant_terms=["p.Val1316Met"],
        context_before_chars=100,
        context_after_chars=100,
        variant_link_radius=200,
    )
    assert excerpts
    assert excerpts[0]["variant_linked"] is False
    assert excerpts[0]["nearest_variant_distance"] > 200


def test_canonical_uniprot_domain_annotation_resolves_boundaries() -> None:
    def domain_for(hgvs_p: str) -> str:
        request = ToolRequest(
            operation="annotate_domain",
            patient_id="CASE_TEST",
            variant_id="CASE_TEST",
            parameters={"hgvs_p": hgvs_p},
        )
        response = VWFDomainAnnotator().invoke(request)
        observation = response.output.resources("Observation")[0]
        return next(component["valueString"] for component in observation["component"] if component["code"]["text"] == "domain")

    assert domain_for("p.Val1316Met") == "VWFA1"
    assert domain_for("p.Ala1500Val") == "VWFA2"
    assert domain_for("p.Ser1506Leu") == "VWFA2"
    assert domain_for("p.Arg1205His") == "TIL4-VWFA1 linker"
    assert domain_for("p.Ala1461Asp") == "VWFA1-VWFA2 linker"
    assert domain_for("p.Asp2449Asn") == "VWFC2"


def test_subtype_tendency_uses_variant_specific_literature_and_domain() -> None:
    bundle = FHIRBundle.of(
        [
            observation(
                observation_id="domain",
                patient_id="CASE_TEST",
                display="VWF mature-protein domain and variant class",
                value="p.Test1316Test; VWFA1; missense",
                components=[{"code": {"text": "domain"}, "valueString": "VWFA1"}],
            ),
            observation(
                observation_id="ripa",
                patient_id="CASE_TEST",
                display="Literature RIPA evidence",
                value="enhanced",
                components=[
                    {"code": {"text": "variant_specific"}, "valueBoolean": True},
                    {"code": {"text": "variant_linked"}, "valueBoolean": True},
                ],
            ),
        ]
    )
    tendencies = infer_subtype_tendency(
        fhir_bundle=bundle,
        ratio=0.45,
        candidate_subtypes=["type_2_candidate"],
    )
    assert tendencies[0].subtype_label == "type_2B"
    assert tendencies[0].confidence == "moderate"


def test_subtype_tendency_ignores_distant_literature_keyword() -> None:
    bundle = FHIRBundle.of(
        [
            observation(
                observation_id="ripa-unlinked",
                patient_id="CASE_TEST",
                display="Literature RIPA evidence",
                value="enhanced",
                components=[
                    {"code": {"text": "variant_specific"}, "valueBoolean": True},
                    {"code": {"text": "variant_linked"}, "valueBoolean": False},
                ],
            )
        ]
    )
    tendencies = infer_subtype_tendency(
        fhir_bundle=bundle,
        ratio=0.45,
        candidate_subtypes=["type_2_candidate"],
    )
    assert tendencies[0].subtype_label == "type_2_vwd"
    assert all(item.subtype_label != "type_2B" for item in tendencies)


def test_mechanism_direction_is_elevated_only_when_external_direction_is_missing() -> None:
    mechanism_item = EvidenceItem(
        source="boltz_mechanism_classifier",
        source_record_id="mechanism-test",
        query="V1316M",
        retrieved_at=utc_now(),
        source_version="test",
        supports=["2B"],
        conclusion="Directional mechanism support",
        evidence_level="mechanism_model",
    )
    no_external = infer_subtype_tendency(
        fhir_bundle=FHIRBundle(),
        ratio=None,
        candidate_subtypes=["unresolved"],
        evidence_items=[mechanism_item],
    )
    assert no_external[0].subtype_label == "type_2B"
    assert no_external[0].score == 1.4
    assert "elevated" in no_external[0].rationale

    curated = FHIRBundle.of(
        [
            observation(
                observation_id="clingen",
                patient_id="CASE_TEST",
                display="ClinGen expert variant classification",
                value="Pathogenic",
                components=[{"code": {"text": "condition"}, "valueString": "von Willebrand disease type 2B"}],
            )
        ]
    )
    with_external = infer_subtype_tendency(
        fhir_bundle=curated,
        ratio=None,
        candidate_subtypes=["type_2_candidate"],
        evidence_items=[mechanism_item],
    )
    type2b = next(item for item in with_external if item.subtype_label == "type_2B")
    assert type2b.score == 2.5
    assert "supportive only" in type2b.rationale
