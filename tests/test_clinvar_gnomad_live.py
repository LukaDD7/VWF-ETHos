"""Unit tests for ClinVar VCV XML, gnomAD v4 GraphQL parsing, and VCEP frequency rules."""

from __future__ import annotations

from vwf_agent.adapters.clinvar_gnomad import (
    ClinVarAdapter,
    GnomadClient,
    build_population_evidence_items,
)
from vwf_agent.normalize import normalize_allele
from vwf_agent.rules_06a import evaluate_06a


def test_clinvar_2024_germline_xml_conflict_and_pmids() -> None:
    xml = """<?xml version="1.0" encoding="UTF-8"?>
    <ClinVarResult-Set>
      <VariationArchive VariationID="17890" Accession="VCV000017890">
        <Classifications>
          <GermlineClassification DateLastEvaluated="2025-02-01">
            <ReviewStatus>criteria provided, conflicting classifications</ReviewStatus>
            <Description>Conflicting classifications of pathogenicity</Description>
          </GermlineClassification>
        </Classifications>
        <ClinicalAssertionList>
          <ClinicalAssertion>
            <ClinVarAccession Acc="SCV000111111" SubmitterName="Lab A"/>
            <Classification DateLastEvaluated="2024-11-10">
              <GermlineClassification>Uncertain significance</GermlineClassification>
              <ReviewStatus>criteria provided, single submitter</ReviewStatus>
            </Classification>
            <TraitSet><Trait><Name><ElementValue>von Willebrand disease type 2B</ElementValue></Name></Trait></TraitSet>
            <ObservedIn><Sample><Zygosity>Heterozygote</Zygosity></Sample></ObservedIn>
            <Citation><ID Source="PubMed">22315491</ID></Citation>
          </ClinicalAssertion>
          <ClinicalAssertion>
            <ClinVarAccession Acc="SCV000222222" SubmitterName="Lab B"/>
            <Classification DateLastEvaluated="2025-01-15">
              <GermlineClassification>Likely pathogenic</GermlineClassification>
            </Classification>
            <TraitSet><Trait><Name><ElementValue>von Willebrand disease</ElementValue></Name></Trait></TraitSet>
            <Citation><ID Source="PubMed">37647632</ID></Citation>
          </ClinicalAssertion>
        </ClinicalAssertionList>
      </VariationArchive>
    </ClinVarResult-Set>"""
    rec = ClinVarAdapter.parse_vcv_xml(xml)
    assert rec.vcv_accession == "VCV000017890"
    assert rec.variation_id == "17890"
    assert rec.germline_classification == "Conflicting classifications of pathogenicity"
    assert rec.conflict_breakdown == {"Uncertain significance": 1, "Likely pathogenic": 1}
    assert rec.all_pmids == ["22315491", "37647632"]
    assert len(rec.submissions) == 2
    assert rec.submissions[0].observed_zygosity == "Heterozygote"


def test_clinvar_accession_attribute_populates_scv_evidence_provenance() -> None:
    xml = """<ClinVarResult-Set>
      <VariationArchive VariationID="12345" Accession="VCV000012345">
        <ClinicalAssertionList>
          <ClinicalAssertion>
            <ClinVarAccession Accession="SCV000987654" SubmitterName="Lab C"/>
            <Classification><GermlineClassification>Uncertain significance</GermlineClassification></Classification>
          </ClinicalAssertion>
        </ClinicalAssertionList>
      </VariationArchive>
    </ClinVarResult-Set>"""
    allele = normalize_allele(
        raw_hgvs_c="c.3797C>A",
        raw_hgvs_p="p.Pro1266Gln",
        exon=28,
    )

    record = ClinVarAdapter.parse_vcv_xml(xml)
    evidence = ClinVarAdapter.to_reference_evidence(record, allele)

    assert record.submissions[0].scv_accession == "SCV000987654"
    assert evidence[0].evidence_id == "CLINVAR_SCV000987654"
    assert evidence[0].source_locator == "VCV000012345/SCV000987654"


def test_gnomad_v4_graphql_popmax_and_gn081_rules() -> None:
    allele = normalize_allele(
        grch38_pos=6019621,
        grch38_ref="G",
        grch38_alt="T",
        raw_hgvs_c="c.3797C>A",
        raw_hgvs_p="p.Pro1266Gln",
        exon=28,
        rsid="rs61749370",
    )
    assert allele.in_vwfp1_homologous_region is True

    # Case 1: High-AF variant in nfe (0.015 > GN081 BS1 0.01) -> BS1 Strong
    variant_payload = {
        "variant_id": "12-6019621-G-T",
        "flags": [],
        "joint": {
            "ac": 1200,
            "an": 160000,
            "af": 0.0075,
            "filters": [],
            "homozygote_count": 3,
            "populations": [
                {"id": "nfe", "ac": 1200, "an": 80000, "homozygote_count": 3},  # 0.015
                {"id": "eas", "ac": 0, "an": 20000, "homozygote_count": 0},
                {"id": "remaining", "ac": 50, "an": 500, "homozygote_count": 0},  # ignored
            ],
        },
    }
    cov_payload = {"region": {"coverage": {"exome": [{"pos": 6019621, "mean": 45.2, "over_20": 0.99}], "genome": []}}}
    pop = GnomadClient.parse_graphql_payload(allele, variant_payload, cov_payload)
    assert pop.qc_pass is True
    assert pop.grpmax_af == 0.015
    assert pop.coverage_adequate is True
    assert pop.an_adequate is True

    allele_bs1 = allele.model_copy(update={"population_freq": pop})
    items_bs1 = build_population_evidence_items(allele_bs1, rule_set_id="CLINGEN_VWD_GN081_V1_0")
    assert len(items_bs1) == 1
    assert items_bs1[0].code == "BS1"
    assert items_bs1[0].strength == "STRONG"

    # Case 2: Absent in gnomAD v4 with low coverage (12x) in VWFP1 region -> PM2 blocked by RC-14!
    low_cov_payload = {"region": {"coverage": {"exome": [{"pos": 6019621, "mean": 12.1, "over_20": 0.2}], "genome": []}}}
    pop_low = GnomadClient.parse_graphql_payload(allele, None, low_cov_payload)
    assert pop_low.status == "NOT_DETECTED"
    assert pop_low.coverage_adequate is False
    allele_low = allele.model_copy(update={"population_freq": pop_low})
    items_low = build_population_evidence_items(allele_low, rule_set_id="CLINGEN_VWD_GN081_V1_0")
    assert len(items_low) == 1
    assert items_low[0].code == "PM2_Supporting"
    assert items_low[0].low_coverage_or_insufficient_an is True

    card = evaluate_06a(
        allele=allele_low,
        disease_subtype="VWD_2B",
        inheritance_mode="AD",
        evidence_items=items_low,
    )
    assert len(card.adopted_evidence) == 0
    assert any(e.exclusion_reason == "VWFP1_LOW_COVERAGE_OR_INSUFFICIENT_AN" for e in card.excluded_evidence)

    # Case 3: GN090 (Type 2N AR) allows PM2_Supporting up to <0.005
    pop_2n = pop.model_copy(update={"grpmax_af": 0.002, "af": 0.001})
    allele_2n = allele.model_copy(update={"population_freq": pop_2n})
    items_2n = build_population_evidence_items(allele_2n, rule_set_id="CLINGEN_VWD_GN090_V1_0")
    assert len(items_2n) == 1 and items_2n[0].code == "PM2_Supporting"
    # Same 0.002 AF does NOT trigger PM2_Supporting under GN081 (<0.0001)
    assert build_population_evidence_items(allele_2n, rule_set_id="CLINGEN_VWD_GN081_V1_0") == []
