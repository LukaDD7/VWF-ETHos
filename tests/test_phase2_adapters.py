"""Phase 2 adapter tests: strict variant-anchored literature query contract,
agent self-correction feedback, allele-level hit classification, local cohort
parsers (BRNO & Heart of Europe + overlap detection), ClinVar VCV XML, and
gnomAD v4 chr12 local slice with VWFP1 guard.
"""

from __future__ import annotations

from pathlib import Path

from vwf_agent.adapters.clinvar_gnomad import ClinVarAdapter, GnomadSliceAdapter
from vwf_agent.adapters.literature import LiteratureRetriever
from vwf_agent.adapters.local_cohorts import (
    detect_brno_hoe_overlaps,
    parse_brno_appendix_text,
    parse_hoe_table_s1_text,
)
from vwf_agent.adapters.query_contract import (
    build_epmc_query,
    build_pubmed_esearch_query,
    classify_allele_hit,
    validate_literature_query,
)
from vwf_agent.normalize import normalize_allele
from vwf_agent.rules_06a import evaluate_06a
from vwf_agent.rules_06b import evaluate_06b
from vwf_agent.store import CheckpointStore


# ---------------------------------------------------------------------------
# 1. Strict Variant Query Contract & Actionable Self-Correction Feedback
# ---------------------------------------------------------------------------

def test_reject_free_text_and_subtype_queries_with_actionable_feedback() -> None:
    allele = normalize_allele(
        raw_hgvs_c="c.3797C>T",
        raw_hgvs_p="p.Pro1266Leu",
        legacy_mature_protein="Pro503Leu",
        expected_ref_aa="Pro",
        rsid="rs61749370",
        exon=28,
        hgmd_publication_raw="Goodeve et al.[PMID:16985174]",
    )

    # Agent tries a noisy free-text / subtype query -> MUST reject BEFORE HTTP
    fb = validate_literature_query(
        {"free_text": "VWD type 2B A1 domain mechanism", "subtype": "2B"},
        allele=allele,
    )
    assert fb.ok is False
    assert "FREE_TEXT_OR_SUBTYPE_QUERY_FORBIDDEN" in fb.error_codes
    assert "free_text" in fb.invalid_fields
    assert "subtype" in fb.invalid_fields
    assert fb.suggested_valid_payload is not None
    assert fb.suggested_valid_payload["rsid"] == "rs61749370"
    assert fb.suggested_valid_payload["hgvs_c"] == "c.3797C>T"
    assert fb.suggested_valid_payload["pmids"] == ["16985174"]

    # Agent uses suggested_valid_payload -> MUST pass immediately!
    fb_fixed = validate_literature_query(fb.suggested_valid_payload, allele=allele)
    assert fb_fixed.ok is True
    assert fb_fixed.validated_query is not None

    pubmed_q = build_pubmed_esearch_query(fb_fixed.validated_query)
    epmc_q = build_epmc_query(fb_fixed.validated_query)
    assert '"rs61749370"[All Fields]' in pubmed_q
    assert '"c.3797C>T"[All Fields]' in pubmed_q
    assert '"Pro503Leu"[All Fields]' in pubmed_q
    assert "2B" not in pubmed_q  # Pass 1 keeps all VWD subtypes open
    assert '"c.3797C>T"' in epmc_q


def test_reject_malformed_identifiers_and_unverified_legacy_protein() -> None:
    fb = validate_literature_query(
        {
            "rsid": "61749370",                # missing 'rs' prefix
            "hgvs_c": "3797 C>T",              # missing 'c.' & has space
            "hgvs_p": "Pro1266",               # missing alt AA & 'p.'
            "legacy_mature_protein": "Pro503Leu",  # legacy_offset_verified=False
            "pmids": ["PMID:16985174"],        # non-numeric prefix
        }
    )
    assert fb.ok is False
    assert "INVALID_RSID_FORMAT" in fb.error_codes
    assert "INVALID_HGVS_C_FORMAT" in fb.error_codes
    assert "INVALID_HGVS_P_FORMAT" in fb.error_codes
    assert "UNVERIFIED_LEGACY_PROTEIN_FORBIDDEN" in fb.error_codes
    assert "INVALID_PMID_FORMAT" in fb.error_codes
    assert len(fb.correction_guidance) >= 5


def test_reject_empty_anchor_query() -> None:
    fb = validate_literature_query({"gene_symbol": "VWF"})
    assert fb.ok is False
    assert "MISSING_STANDARD_VARIANT_IDENTIFIER" in fb.error_codes


def test_post_retrieval_allele_level_classifier_uc09() -> None:
    allele_t = normalize_allele(
        raw_hgvs_c="c.3797C>T",
        raw_hgvs_p="p.Pro1266Leu",
        legacy_mature_protein="Pro503Leu",
        expected_ref_aa="Pro",
        rsid="rs61749370",
    )
    v_match, toks = classify_allele_hit(
        "The patient carried heterozygous c.3797C>T (p.Pro1266Leu) in VWF.", allele_t
    )
    assert v_match == "ALLELE_MATCHED"
    assert "c.3797C>T" in toks

    v_conflict, c_toks = classify_allele_hit(
        "ClinVar entry for rs61749370 reports c.3797C>A (p.Pro1266Gln) in VWF.", allele_t
    )
    assert v_conflict == "CONFLICTING_ALLELE_DETECTED"
    assert len(c_toks) >= 1

    v_check, _ = classify_allele_hit(
        "Cohort study mentioning rs61749370 without nucleotide detail in abstract.", allele_t
    )
    assert v_check == "NEEDS_FULLTEXT_CHECK"


def test_literature_retriever_offline_dry_run_and_rejection(tmp_path: Path) -> None:
    store = CheckpointStore(tmp_path / "cache.sqlite3")
    ret = LiteratureRetriever(store=store)

    bad = ret.retrieve({"mechanism": "2B gain of function"}, online=False)
    assert bad.ok is False
    assert bad.mode == "validation_rejected"
    assert "FREE_TEXT_OR_SUBTYPE_QUERY_FORBIDDEN" in bad.feedback.error_codes

    good = ret.retrieve({"rsid": "rs61749370", "hgvs_c": "c.3797C>T"}, online=False)
    assert good.ok is True
    assert good.mode == "offline_dry_run"
    assert good.pubmed_query_compiled is not None
    assert '"c.3797C>T"[All Fields]' in good.pubmed_query_compiled


# ---------------------------------------------------------------------------
# 2. Local Cohort Parsers (BRNO & Heart of Europe) + Cross-Paper Overlap
# ---------------------------------------------------------------------------

def test_local_cohort_parsers_and_cross_paper_overlap_detection() -> None:
    brno = parse_brno_appendix_text(
        [
            {
                "family": "1",
                "patient": "1",
                "ABO": "O",
                "FVIII:C": "12",
                "VWF:Ag": "15",
                "VWF:GPIb": "13",
                "VWF:CB": "26",
                "VWFpp": "73",
                "HD-RIPA": "16",
                "LD-RIPA": "3",
                "VWF:MM": "normal",
                "hgvs": "p.Arg1205His / c.3614G > A",
                "genotype": "het",
                "final_vwd_type": "1 Vicenza",
            }
        ]
    )
    hoe = parse_hoe_table_s1_text(
        [
            {
                "FN": "10",
                "UPN": "11",
                "FVIII": "12",
                "VWF:Ag": "15",
                "VWF:GPIb": "13",
                "VWF:CB": "26",
                "VWFpp": "73",
                "VWFpp/VWF:Ag": "4.87",
                "Laboratory_phenotype": "1C",
                "VWF:MM_in_house": "NHMWM",
                "VWF:MM_Hydragel": "NHMWM",
                "HGVSp": "p.Arg1205His",
                "HGVSc": "c.3614G > A",
                "Genotype": "het",
                "Genotype_VWD_type": "1C",
            },
            {
                "FN": "189",
                "UPN": "189",
                "FVIII": "42",
                "VWF:Ag": "25",
                "VWF:GPIb": "22",
                "VWF:CB": "24",
                "VWFpp": "30",
                "VWFpp/VWF:Ag": "1.20",
                "Laboratory_phenotype": "1",
                "VWF:MM_in_house": "2A/IIE triplet sub-band",
                "VWF:MM_Hydragel": "NHMWM",
                "HGVSp": "p.Trp1144Gly",
                "HGVSc": "c.3430T > G",
                "Genotype": "het",
                "Genotype_VWD_type": "2A/IIE",
            },
        ]
    )

    brno_checked, hoe_checked, overlaps = detect_brno_hoe_overlaps(brno, hoe)
    assert len(overlaps) == 1
    assert "HOE_UPN11" in brno_checked[0].cross_paper_overlap_ids
    assert "BRNO_F1_P1" in hoe_checked[0].cross_paper_overlap_ids

    # Heart of Europe UPN 11 has VWFpp/VWF:Ag = 4.87 without DDAVP -> SUSPECTED_1C
    card_1c = evaluate_06b(hoe_checked[0])
    assert card_1c.agent_candidate_subtype == "SUSPECTED_1C"
    assert "DDAVP_1H_4H_CLEARANCE_TRIAL" in card_1c.missing_tests


# ---------------------------------------------------------------------------
# 3. ClinVar VCV XML & gnomAD v4 chr12 Local Slice
# ---------------------------------------------------------------------------

def test_clinvar_vcv_xml_parser_produces_non_scoring_reference_items() -> None:
    sample_xml = """
    <ClinVarResult-Set>
      <VariationArchive Accession="VCV000256684">
        <Classifications>
          <GermlineClassification>
            <ReviewStatus>criteria provided, multiple submitters, no conflicts</ReviewStatus>
            <Description>Uncertain significance</Description>
          </GermlineClassification>
        </Classifications>
        <ClinicalAssertion>
          <ClinVarAccession Acc="SCV000123456" SubmitterName="LabA" />
          <Classification><GermlineClassification>Uncertain significance</GermlineClassification></Classification>
          <TraitSet><Trait><Name><ElementValue>von Willebrand disease type 2A</ElementValue></Name></Trait></TraitSet>
          <Citation><ID Source="PubMed">30722078</ID></Citation>
        </ClinicalAssertion>
      </VariationArchive>
    </ClinVarResult-Set>
    """
    rec = ClinVarAdapter.parse_vcv_xml(sample_xml)
    assert rec.vcv_accession == "VCV000256684"
    assert len(rec.submissions) == 1
    assert rec.submissions[0].pmids == ["30722078"]

    allele = normalize_allele(raw_hgvs_c="c.3797C>T", exon=28)
    ref_items = ClinVarAdapter.to_reference_evidence(rec, allele)
    card = evaluate_06a(
        allele=allele,
        disease_subtype="VWD_2A",
        inheritance_mode="AD",
        evidence_items=ref_items,
    )
    assert len(card.adopted_evidence) == 0
    assert card.excluded_evidence[0].exclusion_reason == "DATABASE_LABEL_NOT_PRIMARY_EVIDENCE"


def test_gnomad_slice_adapter_vwfp1_guard(tmp_path: Path) -> None:
    tsv = tmp_path / "gnomad_chr12_slice.tsv"
    tsv.write_text(
        "chrom\tpos\tref\talt\tfilter\tac\tan\taf\tgrpmax_af\tnhomalt\tmean_coverage\tversion\n"
        "12\t6023828\tG\tA\tPASS\t1\t150000\t0.0000067\t0.00002\t0\t35.2\tv4.1\n",
        encoding="utf-8",
    )
    adapter = GnomadSliceAdapter(tsv)

    allele_hit = normalize_allele(
        grch38_chrom="12", grch38_pos=6023828, grch38_ref="G", grch38_alt="A", exon=28
    )
    pop_hit = adapter.lookup(allele_hit)
    assert pop_hit.qc_pass is True
    assert pop_hit.coverage_adequate is True
    assert pop_hit.an_adequate is True
    assert pop_hit.descriptive_af_lt_001 is True

    # Absent allele inside Exon 28 (VWFP1 homologous region) -> coverage_adequate=False
    allele_absent = normalize_allele(
        grch38_chrom="12", grch38_pos=6023999, grch38_ref="C", grch38_alt="T", exon=28
    )
    pop_absent = adapter.lookup(allele_absent)
    assert pop_absent.status == "NOT_DETECTED"
    assert pop_absent.coverage_adequate is False
    assert pop_absent.an_adequate is False
