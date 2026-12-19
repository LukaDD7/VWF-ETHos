"""Phase 2 evidence retrieval adapters for VWF-Variant-Agent.

All literature search adapters enforce strict standard variant-identifier
contracts (`query_contract.py`) and return structured self-correction feedback
instead of executing noisy free-text queries.
"""

from .clinvar_gnomad import (
    ClinVarAdapter,
    ClinVarClient,
    ClinVarRecord,
    GnomadClient,
    GnomadSliceAdapter,
    build_population_evidence_items,
)
from .fulltext_slicer import (
    FullTextHit,
    FullTextSliceResult,
    build_traceable_literature_clues,
    fetch_epmc_fulltext_xml,
    slice_fulltext_xml_for_allele,
)
from .literature import LiteratureRecord, LiteratureRetriever, RetrievalBatchResult
from .local_cohorts import (
    detect_brno_hoe_overlaps,
    extract_pdf_text,
    load_local_cohort_cases,
    match_cases_for_allele,
    parse_brno_appendix_text,
    parse_hoe_table_s1_text,
)
from .predictors import PredictorScores, PredictorSliceAdapter, build_predictor_evidence_items
from .query_contract import (
    AlleleMatchVerdict,
    ToolValidationFeedback,
    VariantLiteratureQuery,
    build_epmc_query,
    build_pubmed_esearch_query,
    classify_allele_hit,
    validate_literature_query,
)

__all__ = [
    "AlleleMatchVerdict",
    "ClinVarAdapter",
    "ClinVarClient",
    "ClinVarRecord",
    "FullTextHit",
    "FullTextSliceResult",
    "GnomadClient",
    "GnomadSliceAdapter",
    "LiteratureRecord",
    "LiteratureRetriever",
    "PredictorScores",
    "PredictorSliceAdapter",
    "RetrievalBatchResult",
    "ToolValidationFeedback",
    "VariantLiteratureQuery",
    "build_epmc_query",
    "build_population_evidence_items",
    "build_predictor_evidence_items",
    "build_pubmed_esearch_query",
    "build_traceable_literature_clues",
    "classify_allele_hit",
    "detect_brno_hoe_overlaps",
    "fetch_epmc_fulltext_xml",
    "extract_pdf_text",
    "load_local_cohort_cases",
    "match_cases_for_allele",
    "parse_brno_appendix_text",
    "parse_hoe_table_s1_text",
    "slice_fulltext_xml_for_allele",
    "validate_literature_query",
]
