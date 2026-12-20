"""Resumable end-to-end offline/live pilot orchestration for VWF variants."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

from pydantic import Field

from .adapters.clinvar_gnomad import (
    ClinVarAdapter,
    ClinVarClient,
    ClinVarRecord,
    GnomadClient,
    build_population_evidence_items,
)
from .adapters.fulltext_slicer import (
    FULLTEXT_FETCH_FAILURES,
    FullTextFetchStatus,
    FullTextHit,
    FullTextSliceResult,
    build_traceable_literature_clues,
    classify_epmc_fetch_error,
    fetch_epmc_fulltext_xml,
    slice_fulltext_xml_for_allele,
)
from .adapters.literature import LiteratureRetriever
from .adapters.local_cohorts import load_local_cohort_cases, match_cases_for_allele
from .adapters.predictors import PredictorSliceAdapter, PredictorScores, build_predictor_evidence_items
from .adapters.query_contract import build_query_from_allele
from .env_loader import load_dotenv_if_present, redact_secret_values
from .excel_ingest import load_clinvar_hgmd_merge, select_pilot_vus_cohort
from .llm_extractor import (
    PM3_PHASE_UNCONFIRMED,
    QUOTE_ALLELE_MISMATCH,
    ExtractionBundle,
    extract_from_text_with_llm,
    prepare_bundle_for_06a,
    verify_extraction_bundle,
)
from .reporter import export_deliverables
from .rules_06a import select_rule_set
from .schemas import (
    CaseFamilyRecord,
    DiseaseSubtypeScope,
    EvidenceItem,
    GatewayRouteSpec,
    InheritanceMode,
    NormalizedAllele,
    PathogenicityCard06A,
    PopulationFrequency,
    ReviewConflictLogEntry,
    TechnicalCallReceipt,
    Wire,
)
from .state_machine import AssessmentTarget, PipelineResult, VwfReassessmentPipeline
from .store import CheckpointStore, sha256_bytes, utc_now_iso

_PMID_RE = re.compile(r"^\d{7,9}$")


class EndToEndConfig(Wire):
    excel: Path
    output_dir: Path
    run_id: str = "pilot-exon28-e2e-v01"
    exon: int | None = 28
    hgmd_dm_only: bool = False
    limit: int = 5
    max_pmcids_per_variant: int = 5
    cohorts_dir: Path | None = Path("data/cohorts")
    predictors_tsv: Path | None = None
    online: bool = False
    execute_llm: bool = False
    env_file: Path | None = None
    max_results: int = 25
    shared_cache_db: Path | None = Path("data/cache/vwf_source_cache.sqlite3")
    backfill_failed_from: list[Path] = Field(default_factory=list)


def _infer_scope(hgmd_disease: str | None) -> tuple[DiseaseSubtypeScope, InheritanceMode]:
    text = (hgmd_disease or "").lower()
    if "2n" in text:
        return "VWD_2N", "AR"
    if "2b" in text:
        return "VWD_2B", "AD"
    if "2m" in text:
        return "VWD_2M", "AD"
    if "2a" in text:
        return "VWD_2A", "AD"
    if "type 3" in text or "vwd 3" in text or "type iii" in text:
        return "VWD_3", "AR"
    if "type 1" in text or "vwd 1" in text or "type i" in text:
        return "VWD_1", "AD"
    return "VWD_UNSPECIFIED", "UNSPECIFIED"


def _receipt_status(source_status: str, *, online: bool) -> str:
    if source_status == "DRY_RUN":
        return "DRY_RUN"
    if source_status in FULLTEXT_FETCH_FAILURES or source_status in {"PARSE_ERROR", "NO_GRCH38_COORDS"}:
        return "TECHNICAL_UNSCORED"
    if not online and source_status in {"NOT_FOUND", "NOT_QUERIED"}:
        return "DRY_RUN"
    return "COMPLETE"


def _make_receipt(
    *,
    call_key: str,
    stage: str,
    status: str,
    request_material: str,
    requested_model: str,
    error_code: str | None = None,
    error_message: str | None = None,
) -> TechnicalCallReceipt:
    return TechnicalCallReceipt(
        call_key=call_key,
        stage=stage,
        status=status,  # type: ignore[arg-type]
        requested_model=requested_model,
        request_sha256=sha256_bytes(request_material.encode("utf-8")),
        error_code=error_code,
        error_message=redact_secret_values(error_message)[:500] if error_message else None,
    )


def _make_source_receipt(
    *,
    call_key: str,
    stage: str,
    source_status: str,
    request_material: str,
    error_message: str | None = None,
    online: bool,
) -> TechnicalCallReceipt:
    status = _receipt_status(source_status, online=online)
    error_code = source_status if status == "TECHNICAL_UNSCORED" else None
    return _make_receipt(
        call_key=call_key,
        stage=stage,
        status=status,
        request_material=request_material,
        requested_model=stage.lower(),
        error_code=error_code,
        error_message=error_message,
    )


def _union_pmids(allele: NormalizedAllele, clinvar_pmids: list[str]) -> list[str]:
    ordered: list[str] = []
    for pmid in [*allele.hgmd_publications, *clinvar_pmids]:
        cleaned = str(pmid).strip()
        if _PMID_RE.fullmatch(cleaned) and cleaned not in ordered:
            ordered.append(cleaned)
    return ordered


def _allele_with_clinvar_coordinates(
    allele: NormalizedAllele,
    clinvar_record: ClinVarRecord | None,
) -> tuple[NormalizedAllele, str | None]:
    """Fill missing GRCh38 coordinates only from a parsed ClinVar VCV XML location."""
    if allele.grch38_pos is not None and allele.grch38_ref and allele.grch38_alt:
        return allele, "NORMALIZED_INPUT"
    if (
        clinvar_record is None
        or clinvar_record.grch38_chrom is None
        or clinvar_record.grch38_pos is None
        or not clinvar_record.grch38_ref
        or not clinvar_record.grch38_alt
    ):
        return allele, None

    return (
        allele.model_copy(
            update={
                "grch38_chrom": clinvar_record.grch38_chrom,
                "grch38_pos": clinvar_record.grch38_pos,
                "grch38_ref": clinvar_record.grch38_ref,
                "grch38_alt": clinvar_record.grch38_alt,
            }
        ),
        "CLINVAR_VCV_XML",
    )


def _matched_fulltext_hits(slice_result: FullTextSliceResult) -> list[FullTextHit]:
    return [
        hit
        for hit in slice_result.allele_matched_hits
        if hit.allele_match_verdict == "ALLELE_MATCHED" and hit.allele_key == slice_result.allele_key
    ]


def _fetch_fulltext_with_run_negative_cache(
    pmcid: str,
    *,
    store: CheckpointStore,
    online: bool,
    failure_cache: dict[str, tuple[FullTextFetchStatus, str | None]],
) -> tuple[str | None, FullTextFetchStatus, str | None, bool]:
    """Fetch once per run for each PMCID that has already failed."""
    cached_failure = failure_cache.get(pmcid)
    if cached_failure is not None:
        status, original_error = cached_failure
        message = f"Run-scoped negative cache reused for {pmcid}"
        if original_error:
            message = f"{message}: {original_error}"
        return None, status, message, True

    xml_text, status, error_message = fetch_epmc_fulltext_xml(
        pmcid,
        store=store,
        online=online,
    )
    if xml_text is None and status not in {"DRY_RUN", "NO_PMCID"}:
        failure_cache[pmcid] = (status, error_message)
    return xml_text, status, error_message, False


def _prepare_extraction_hit(
    bundle: ExtractionBundle,
    *,
    allele: NormalizedAllele,
    scope: DiseaseSubtypeScope,
    hit: FullTextHit,
) -> tuple[list[EvidenceItem], list[EvidenceItem], list[CaseFamilyRecord], list[str]]:
    held: list[EvidenceItem] = []
    verified, warnings = verify_extraction_bundle(
        bundle,
        target_allele=allele,
        passage_text=hit.verbatim_text,
        source_locator=hit.locator,
        table_row_text=hit.table_row_text,
        held_evidence=held,
    )
    if bundle.source_pmid != hit.pmid:
        return [], held, [], [
            f"BUNDLE_SOURCE_PMID_MISMATCH:{bundle.source_pmid}!={hit.pmid}", *warnings
        ]
    prepared, scoreable, criteria_held = prepare_bundle_for_06a(
        verified,
        pmcid=hit.pmcid,
        disease_subtype=scope,
        passage_text=hit.verbatim_text,
    )
    return scoreable, [*held, *criteria_held], prepared.cases, warnings


def _apply_held_evidence_review(card: PathogenicityCard06A, held_items: list[EvidenceItem]) -> None:
    if not held_items:
        return
    for item in held_items:
        if item not in card.excluded_evidence:
            card.excluded_evidence.append(item)
    card.status = "NEEDS_HUMAN_REVIEW"
    card.human_review_required = True
    reasons_by_exclusion = {
        "PP1_REQUIRES_FAMILY_LEVEL_COSEGREGATION_OF_MULTIPLE_AFFECTED_MEMBERS": (
            "PP1 held because family-level co-segregation of multiple affected members was not established",
            "FAMILY_LEVEL_COSEGREGATION_OF_MULTIPLE_AFFECTED_MEMBERS",
        ),
        "PS4_REQUIRES_MULTIPLE_INDEPENDENT_PROBANDS_OR_CASE_CONTROL_SUPPORT": (
            "PS4 held because independent proband counts or case-control support was not established",
            "MULTIPLE_INDEPENDENT_PROBANDS_OR_CASE_CONTROL_SUPPORT",
        ),
        "PP4_REQUIRES_VWD_2B_SPECIFIC_PHENOTYPE_EVIDENCE": (
            "PP4 held pending VWD 2B-specific phenotype support",
            "VWD_2B_SPECIFIC_PHENOTYPE_EVIDENCE_FOR_PP4",
        ),
        "PS4_NORMAL_PHENOTYPE_CONFLICT": (
            "PS4 held because the quoted source describes a normal or near-normal phenotype",
            "PS4_NORMAL_PHENOTYPE_CONFLICT_REQUIRES_REVIEW",
        ),
        "PS3_ASSAY_VERIFICATION_REQUIRED": (
            "PS3 held pending review of experimental assay and controls",
            "PS3_EXPERIMENTAL_ASSAY_AND_CONTROLS_REVIEW",
        ),
        "PS3_EXPERIMENTAL_FUNCTIONAL_EVIDENCE_REQUIRED": (
            "PS3 held because the quote does not establish experimental functional validation",
            "PS3_EXPERIMENTAL_FUNCTIONAL_VALIDATION_REQUIRED",
        ),
        "PS3_VARIANT_SUMMARY_NOT_ADMISSIBLE": (
            "PS3 held because the source granularity is a variant summary",
            "PS3_CASE_OR_EXPERIMENT_LEVEL_SOURCE_REQUIRED",
        ),
        "PS3_MISSING_EXPERIMENTAL_CONTROLS": (
            "PS3 held pending experimental control adequacy review",
            "PS3_EXPERIMENTAL_CONTROL_ADEQUACY_REVIEW",
        ),
        "PS3_PP4_SAME_QUOTE_CONFLICT": (
            "PS3 and PP4 from the same normalized quote cannot both be adopted",
            "PS3_PP4_SAME_SOURCE_QUOTE_CONFLICT_REVIEW",
        ),
        "PP4_DUAL_GENE_UNCONFIRMED_PHASE": (
            "PP4 held because the quote mixes non-VWF gene variants with unconfirmed phase",
            "PP4_DUAL_GENE_UNCONFIRMED_PHASE_REVIEW",
        ),
    }
    human_reasons = list(card.human_review_reasons)
    missing_evidence = list(card.missing_evidence)
    for item in held_items:
        reason_pair = reasons_by_exclusion.get(item.exclusion_reason)
        if reason_pair:
            human_reasons.append(reason_pair[0])
            missing_evidence.append(reason_pair[1])
        if item.exclusion_reason == QUOTE_ALLELE_MISMATCH:
            human_reasons.append(f"Quote does not identify the target allele ({item.evidence_id})")
            missing_evidence.append("VERIFIED_QUOTE_OR_TABLE_ROW_FOR_TARGET_ALLELE")
        if item.depends_on_unconfirmed_phase and item.phase_status == "UNCONFIRMED":
            human_reasons.append(f"Unconfirmed phase for {item.code} ({item.evidence_id})")
            missing_evidence.append(f"PHASE_CONFIRMATION_REQUIRED_FOR_{item.code}")
    card.human_review_reasons = list(dict.fromkeys(human_reasons))
    card.missing_evidence = list(dict.fromkeys(missing_evidence))


def _apply_held_pp4_review(card: PathogenicityCard06A, held_items: list[EvidenceItem]) -> None:
    """Backward-compatible wrapper for the Phase 3.1 PP4 review helper."""
    _apply_held_evidence_review(card, held_items)


def _technical_review_entry(
    *,
    entry_id: str,
    target_id: str,
    categories: list[str],
    details: list[str],
) -> dict[str, Any]:
    return ReviewConflictLogEntry(
        entry_id=entry_id,
        target_type="VARIANT_06A",
        target_id=target_id,
        conflict_categories=categories,
        agent_candidate="TECHNICAL_OR_PROVENANCE_REVIEW_REQUIRED",
        missing_evidence=details,
        rule_version="PHASE3_E2E_AUDIT",
        created_at_iso=utc_now_iso(),
    ).model_dump()


def _append_audit_review_entries(
    output_path: Path,
    *,
    receipts: list[TechnicalCallReceipt],
    quarantined: list[tuple[str, FullTextHit]],
    verification_warnings: list[tuple[str, str]],
    held_evidence: list[tuple[str, EvidenceItem]],
) -> None:
    entries = json.loads(output_path.read_text(encoding="utf-8")) if output_path.exists() else []
    next_id = len(entries) + 1

    for receipt in receipts:
        if receipt.status not in {"TECHNICAL_UNSCORED", "SCHEMA_REJECTED", "QUOTA_BLOCKED"}:
            continue
        categories = [receipt.status]
        if receipt.error_code:
            categories.append(receipt.error_code)
        details = [receipt.error_message] if receipt.error_message else []
        entries.append(
            _technical_review_entry(
                entry_id=f"E2E-REV-{next_id:04d}",
                target_id=receipt.call_key,
                categories=categories,
                details=details,
            )
        )
        next_id += 1

    for allele_key, hit in quarantined:
        entries.append(
            _technical_review_entry(
                entry_id=f"E2E-REV-{next_id:04d}",
                target_id=allele_key,
                categories=[
                    "CONFLICTING_ALLELE_DETECTED",
                    f"PMID:{hit.pmid}",
                    f"PMCID:{hit.pmcid}",
                ],
                details=[hit.locator, hit.verbatim_text],
            )
        )
        next_id += 1

    for allele_key, warning in verification_warnings:
        entries.append(
            _technical_review_entry(
                entry_id=f"E2E-REV-{next_id:04d}",
                target_id=allele_key,
                categories=["EXTRACTION_VERIFICATION_REJECTED"],
                details=[warning],
            )
        )
        next_id += 1

    for allele_key, item in held_evidence:
        categories = [
            "CASE_EVIDENCE_ADMISSION_REJECTED",
            item.code.strip().upper(),
            item.exclusion_reason or "UNSPECIFIED_EVIDENCE_GATE",
        ]
        if item.depends_on_unconfirmed_phase and item.phase_status == "UNCONFIRMED":
            categories.append(PM3_PHASE_UNCONFIRMED)
        entries.append(
            _technical_review_entry(
                entry_id=f"E2E-REV-{next_id:04d}",
                target_id=allele_key,
                categories=list(dict.fromkeys(categories)),
                details=[
                    item.evidence_id,
                    item.source_locator,
                    item.verbatim_quote or "",
                ],
            )
        )
        next_id += 1

    output_path.write_text(json.dumps(entries, ensure_ascii=False, indent=2), encoding="utf-8")


def _receipt_cache_for_call(
    store: CheckpointStore,
    run_id: str,
    call_key: str,
) -> list[TechnicalCallReceipt]:
    found = []
    for record in store.list_receipts(run_id):
        if record.get("call_key") in {call_key, f"{call_key}:repair1"}:
            found.append(TechnicalCallReceipt.model_validate(record))
    return found


def run_end_to_end_pilot(config: EndToEndConfig) -> PipelineResult:
    """Run cohort ingestion, enrichment, extraction, scoring, and export."""
    load_dotenv_if_present(config.env_file)
    if config.limit < 1:
        raise ValueError("limit must be at least 1")
    if config.max_pmcids_per_variant < 0:
        raise ValueError("max_pmcids_per_variant must be zero or greater")

    config.output_dir.mkdir(parents=True, exist_ok=True)
    excel_path = config.excel
    if not excel_path.is_file():
        raise FileNotFoundError(f"Cohort workbook does not exist: {excel_path}")

    store = CheckpointStore(
        config.output_dir / "state.sqlite3",
        shared_cache_path=config.shared_cache_db,
    )
    imported_cache_entries = sum(
        store.import_successful_caches(prior_output / "state.sqlite3")
        for prior_output in config.backfill_failed_from
    )
    all_receipts: list[TechnicalCallReceipt] = []

    def record_receipt(receipt: TechnicalCallReceipt) -> None:
        all_receipts.append(receipt)
        store.save_receipt(config.run_id, receipt.call_key, receipt.model_dump())

    quarantined_hits: list[tuple[str, FullTextHit]] = []
    verification_warnings: list[tuple[str, str]] = []
    warnings: list[str] = []
    fulltext_failure_cache: dict[str, tuple[FullTextFetchStatus, str | None]] = {}
    fulltext_negative_cache_reuse_count = 0
    held_pp4_by_allele: dict[str, list[EvidenceItem]] = {}
    held_case_evidence_by_allele: dict[str, list[EvidenceItem]] = {}
    batch_quota_blocked = False
    batch_quota_block_call_key: str | None = None

    all_alleles = load_clinvar_hgmd_merge(excel_path)
    cohort = select_pilot_vus_cohort(
        all_alleles,
        exon_filter=config.exon,
        require_hgmd_dm=config.hgmd_dm_only,
        limit=config.limit,
    )
    store.save_checkpoint(
        config.run_id,
        "E2E_INGEST",
        "DONE",
        {"allele_keys": [allele.allele_key for allele in cohort], "count": len(cohort)},
    )

    local_cases: list[CaseFamilyRecord] = []
    overlap_rows: list[dict[str, str]] = []
    if config.cohorts_dir is not None:
        local_cases, overlap_rows, cohort_warnings = load_local_cohort_cases(config.cohorts_dir)
        warnings.extend(cohort_warnings)

    predictor_adapter: PredictorSliceAdapter | None = None
    if config.predictors_tsv is not None:
        try:
            predictor_adapter = PredictorSliceAdapter(config.predictors_tsv)
        except Exception as exc:  # noqa: BLE001
            warnings.append(f"PREDICTOR_SLICE_UNAVAILABLE:{type(exc).__name__}:{exc}")

    predictor_slice_status = (
        "NOT_CONFIGURED"
        if config.predictors_tsv is None
        else "CONFIGURED"
        if predictor_adapter is not None
        else "UNAVAILABLE"
    )

    clinvar_client = ClinVarClient(store=store)
    gnomad_client = GnomadClient(store=store)
    literature_retriever = LiteratureRetriever(store=store)
    predictor_warning = next(
        (warning for warning in warnings if warning.startswith("PREDICTOR_SLICE_UNAVAILABLE:")),
        None,
    )
    if predictor_warning:
        record_receipt(
            _make_receipt(
                call_key=f"{config.run_id}:predictor-slice",
                stage="PREDICTOR_ENRICHMENT",
                status="TECHNICAL_UNSCORED",
                request_material=str(config.predictors_tsv),
                requested_model="predictor-slice-adapter",
                error_code="PREDICTOR_SLICE_UNAVAILABLE",
                error_message=predictor_warning,
            )
        )

    if config.execute_llm:
        try:
            llm_route: GatewayRouteSpec | None = GatewayRouteSpec.from_env()
            route_error: str | None = None
        except Exception as exc:  # noqa: BLE001
            llm_route = None
            route_error = str(exc)
    else:
        llm_route = None
        route_error = None

    targets: list[AssessmentTarget] = []
    matched_local_cases_by_allele: dict[str, list[CaseFamilyRecord]] = {}
    variant_audit: list[dict[str, Any]] = []
    llm_cases: list[CaseFamilyRecord] = []
    for allele in cohort:
        scope, inheritance = _infer_scope(allele.hgmd_disease)
        rule_set_id, _, _ = select_rule_set(scope, inheritance)

        cv_key = f"{config.run_id}:clinvar:{allele.allele_key}"
        gn_key = f"{config.run_id}:gnomad:{allele.allele_key}"
        try:
            clinvar_record = clinvar_client.fetch_for_allele(allele, online=config.online)
        except Exception as exc:  # noqa: BLE001
            clinvar_record = None
            cv_error = str(exc)
            cv_status = "HTTP_UNAVAILABLE"
            cv_pmids: list[str] = []
            reference_items: list[EvidenceItem] = []
        else:
            cv_error = clinvar_record.error_message
            cv_status = clinvar_record.fetch_status
            cv_pmids = clinvar_record.all_pmids
            reference_items = ClinVarAdapter.to_reference_evidence(clinvar_record, allele)
        record_receipt(
            _make_source_receipt(
                call_key=cv_key,
                stage="CLINVAR_RETRIEVAL",
                source_status=cv_status,
                request_material=f"clinvar:{allele.allele_key}:{allele.clinvar_vcv or ''}",
                error_message=cv_error,
                online=config.online,
            )
        )

        gnomad_allele, coordinate_source = _allele_with_clinvar_coordinates(allele, clinvar_record)
        try:
            population_frequency, gnomad_status, gnomad_error = gnomad_client.fetch_for_allele(
                gnomad_allele, online=config.online
            )
        except Exception as exc:  # noqa: BLE001
            population_frequency = PopulationFrequency(
                source="gnomAD_v4.1_graphql",
                status="NOT_REPORTED",
                dataset="joint",
            )
            gnomad_status = "HTTP_UNAVAILABLE"
            gnomad_error = str(exc)
        if population_frequency.source != "gnomAD_v4.1_graphql":
            population_frequency = PopulationFrequency(
                source="gnomAD_v4.1_graphql",
                status="NOT_REPORTED",
                dataset="joint",
            )
        record_receipt(
            _make_source_receipt(
                call_key=gn_key,
                stage="GNOMAD_V4_1_RETRIEVAL",
                source_status=gnomad_status,
                request_material=f"gnomad_v4.1:{allele.allele_key}",
                error_message=gnomad_error,
                online=config.online,
            )
        )

        enriched_allele = gnomad_allele.model_copy(update={"population_freq": population_frequency})
        pmid_union = _union_pmids(allele, cv_pmids)
        query = build_query_from_allele(enriched_allele, max_results=config.max_results)
        query["pmids"] = pmid_union
        try:
            literature = literature_retriever.retrieve(
                query,
                allele=enriched_allele,
                online=config.online,
            )
        except Exception as exc:  # noqa: BLE001
            literature = None
            literature_error = str(exc)
            retrieval_status = "HTTP_UNAVAILABLE"
        else:
            literature_error = "; ".join(literature.warnings) if literature.warnings else None
            if not literature.ok:
                retrieval_status = "SCHEMA_REJECTED"
                literature_error = "; ".join(literature.feedback.error_codes)
            elif literature.mode == "offline_dry_run":
                retrieval_status = "DRY_RUN"
                literature_error = None
            elif literature.warnings:
                retrieval_status = "HTTP_UNAVAILABLE"
            else:
                retrieval_status = "COMPLETE"

        lit_key = f"{config.run_id}:literature:{allele.allele_key}"
        record_receipt(
            _make_receipt(
                call_key=lit_key,
                stage="LITERATURE_RETRIEVAL",
                status="TECHNICAL_UNSCORED" if retrieval_status == "HTTP_UNAVAILABLE" else (
                    "SCHEMA_REJECTED" if retrieval_status == "SCHEMA_REJECTED" else retrieval_status
                ),
                request_material=json.dumps(query, sort_keys=True),
                requested_model="pubmed-europe-pmc-retriever",
                error_code=retrieval_status
                if retrieval_status in FULLTEXT_FETCH_FAILURES or retrieval_status == "SCHEMA_REJECTED"
                else None,
                error_message=literature_error,
            )
        )

        slice_results: list[FullTextSliceResult] = []
        if literature is not None:
            oa_records = [
                record
                for record in literature.records
                if record.fulltext_xml_available and record.pmcid
            ][: config.max_pmcids_per_variant]
        else:
            oa_records = []
        for record in oa_records:
            try:
                xml_text, fetch_status, fetch_error, negative_cache_hit = (
                    _fetch_fulltext_with_run_negative_cache(
                        str(record.pmcid),
                        store=store,
                        online=config.online,
                        failure_cache=fulltext_failure_cache,
                    )
                )
                if negative_cache_hit:
                    fulltext_negative_cache_reuse_count += 1
                if xml_text is not None:
                    slice_result = slice_fulltext_xml_for_allele(
                        xml_text,
                        allele=enriched_allele,
                        pmid=record.pmid,
                        pmcid=str(record.pmcid),
                    )
                else:
                    slice_result = FullTextSliceResult(
                        pmid=record.pmid,
                        pmcid=record.pmcid,
                        allele_key=enriched_allele.allele_key,
                        fetch_status=fetch_status,
                        error_message=fetch_error,
                    )
            except Exception as exc:  # noqa: BLE001
                fetch_status = classify_epmc_fetch_error(exc)
                fetch_error = str(exc)
                slice_result = FullTextSliceResult(
                    pmid=record.pmid,
                    pmcid=record.pmcid,
                    allele_key=enriched_allele.allele_key,
                    fetch_status=fetch_status,
                    error_message=fetch_error,
                )
            slice_results.append(slice_result)
            record_receipt(
                _make_source_receipt(
                    call_key=f"{config.run_id}:fulltext:{allele.allele_key}:{record.pmcid}",
                    stage="FULLTEXT_XML_RETRIEVAL",
                    source_status=slice_result.fetch_status,
                    request_material=f"epmc_fulltext:{record.pmcid}:{allele.allele_key}",
                    error_message=slice_result.error_message,
                    online=config.online,
                )
            )

            quarantined_hits.extend(
                (allele.allele_key, hit) for hit in slice_result.conflicting_allele_hits
            )

        evidence_items = list(reference_items)
        evidence_items.extend(
            build_population_evidence_items(enriched_allele, rule_set_id=rule_set_id)
        )
        evidence_items.extend(build_traceable_literature_clues(enriched_allele, slice_results))

        predictor_scores: PredictorScores | None = None
        if predictor_adapter is not None:
            try:
                predictor_scores = predictor_adapter.lookup(enriched_allele)
                evidence_items.extend(
                    build_predictor_evidence_items(
                        enriched_allele,
                        predictor_scores,
                        rule_set_id=rule_set_id,
                    )
                )
            except Exception as exc:  # noqa: BLE001
                predictor_lookup_warning = (
                    f"PREDICTOR_LOOKUP_UNAVAILABLE:{allele.allele_key}:{type(exc).__name__}:{exc}"
                )
                warnings.append(predictor_lookup_warning)
                record_receipt(
                    _make_receipt(
                        call_key=f"{config.run_id}:predictor:{allele.allele_key}",
                        stage="PREDICTOR_ENRICHMENT",
                        status="TECHNICAL_UNSCORED",
                        request_material=f"{config.predictors_tsv}:{allele.allele_key}",
                        requested_model="predictor-slice-adapter",
                        error_code=type(exc).__name__,
                        error_message=predictor_lookup_warning,
                    )
                )

        allele_cases = match_cases_for_allele(enriched_allele, local_cases)
        matched_local_cases_by_allele[allele.allele_key] = allele_cases
        target = AssessmentTarget(
            allele=enriched_allele,
            disease_subtype=scope,
            inheritance_mode=inheritance,
            evidence_items=evidence_items,
        )

        llm_statuses: list[str] = []
        extraction_locators: list[str] = []
        for slice_result in slice_results:
            for hit in _matched_fulltext_hits(slice_result):
                hit_digest = sha256_bytes(f"{hit.locator}\n{hit.verbatim_text}".encode())[:12]
                call_key = f"{config.run_id}:llm:{allele.allele_key}:{hit.pmid}:{hit_digest}"
                route_key = (
                    f"{llm_route.base_url}|{llm_route.model_name}"
                    if llm_route is not None
                    else "dry-run"
                )
                route_digest = sha256_bytes(route_key.encode())[:12]
                cache_key = f"e2e_extraction:{call_key}:{route_digest}"
                cached_extraction = store.cache_get(cache_key)
                used_cached_extraction = False
                if config.execute_llm and batch_quota_blocked:
                    per_call_receipts = [
                        _make_receipt(
                            call_key=call_key,
                            stage="EXTRACT_STRUCTURED_EVIDENCE",
                            status="QUOTA_BLOCKED",
                            request_material=f"batch-short-circuit:{allele.allele_key}:{hit.locator}",
                            requested_model=llm_route.model_name if llm_route else "unconfigured-llm-route",
                            error_code="BATCH_SHORT_CIRCUITED_AFTER_QUOTA_BLOCK",
                            error_message=(
                                "Batch short-circuited after quota exhaustion at "
                                f"{batch_quota_block_call_key or 'an earlier LLM call'}."
                            ),
                        )
                    ]
                    extracted_bundle = None
                elif config.execute_llm and cached_extraction and isinstance(cached_extraction.get("bundle"), dict):
                    extracted_bundle = ExtractionBundle.model_validate(cached_extraction["bundle"])
                    cached_receipts = _receipt_cache_for_call(store, config.run_id, call_key)
                    all_receipts.extend(cached_receipts)
                    per_call_receipts = cached_receipts
                    used_cached_extraction = True
                else:
                    per_call_receipts: list[TechnicalCallReceipt] = []
                    if config.execute_llm and route_error:
                        receipt = _make_receipt(
                            call_key=call_key,
                            stage="EXTRACT_STRUCTURED_EVIDENCE",
                            status="TECHNICAL_UNSCORED",
                            request_material=hit.verbatim_text,
                            requested_model=llm_route.model_name if llm_route else "unconfigured-llm-route",
                            error_code="LLM_ROUTE_CONFIGURATION_ERROR",
                            error_message=route_error,
                        )
                        per_call_receipts.append(receipt)
                        extracted_bundle = None
                    else:
                        extracted_bundle, _ = extract_from_text_with_llm(
                            call_key=call_key,
                            source_pmid=hit.pmid,
                            allele_key=allele.allele_key,
                            passage_text=hit.verbatim_text,
                            source_locator=hit.locator,
                            route=llm_route,
                            execute=config.execute_llm,
                            receipt_sink=per_call_receipts,
                        )
                if not used_cached_extraction:
                    for receipt in per_call_receipts:
                        record_receipt(receipt)
                        if receipt.status == "QUOTA_BLOCKED":
                            batch_quota_blocked = True
                            if batch_quota_block_call_key is None:
                                batch_quota_block_call_key = receipt.call_key
                evidence_items_from_llm: list[EvidenceItem] = []
                cases_from_llm: list[CaseFamilyRecord] = []
                if extracted_bundle is not None:
                    evidence_items_from_llm, held_items, cases_from_llm, verify_warnings = (
                        _prepare_extraction_hit(extracted_bundle, allele=enriched_allele, scope=scope, hit=hit)
                    )
                    verification_warnings.extend(
                        (allele.allele_key, warning) for warning in verify_warnings
                    )
                    for item in held_items:
                        holding_area = (
                            held_pp4_by_allele if item.code.strip().upper() == "PP4"
                            else held_case_evidence_by_allele
                        )
                        holding_area.setdefault(allele.allele_key, []).append(item)
                    if not used_cached_extraction and extracted_bundle.source_pmid == hit.pmid:
                        prepared_bundle = extracted_bundle.model_copy(update={
                            "evidence_items": evidence_items_from_llm + held_items,
                            "cases": cases_from_llm,
                        })
                        store.cache_put(
                            cache_key,
                            "e2e_verified_extraction",
                            {"bundle": prepared_bundle.model_dump(), "warnings": verify_warnings},
                        )
                evidence_items.extend(evidence_items_from_llm)
                llm_cases.extend(cases_from_llm)
                if used_cached_extraction:
                    llm_statuses.extend(
                        receipt.status for receipt in _receipt_cache_for_call(store, config.run_id, call_key)
                    )
                else:
                    llm_statuses.extend(receipt.status for receipt in per_call_receipts)
                if not any(
                    receipt.error_code == "BATCH_SHORT_CIRCUITED_AFTER_QUOTA_BLOCK"
                    for receipt in per_call_receipts
                ):
                    extraction_locators.append(hit.locator)

        if not extraction_locators:
            no_input_status = "SKIPPED_NO_INPUT" if config.execute_llm else "DRY_RUN"
            record_receipt(
                _make_receipt(
                    call_key=f"{config.run_id}:llm:{allele.allele_key}:no-matched-passage",
                    stage="EXTRACT_STRUCTURED_EVIDENCE",
                    status=no_input_status,
                    request_material=f"{allele.allele_key}:no-allele-matched-fulltext-passage",
                    requested_model=llm_route.model_name if llm_route else "deterministic-dry-run",
                    error_code="NO_ALLELE_MATCHED_PASSAGES",
                )
            )
            llm_statuses.append(no_input_status)

        target.evidence_items = evidence_items
        targets.append(target)

        variant_audit.append(
            {
                "allele_key": enriched_allele.allele_key,
                "canonical_hgvs_c": enriched_allele.canonical_hgvs_c,
                "canonical_hgvs_p": enriched_allele.canonical_hgvs_p,
                "rsid": enriched_allele.rsid,
                "disease_subtype": scope,
                "inheritance_mode": inheritance,
                "rule_set_id": rule_set_id,
                "clinvar_fetch_status": cv_status,
                "clinvar_vcv": clinvar_record.vcv_accession if clinvar_record else None,
                "clinvar_grch38_coordinates": {
                    "chrom": enriched_allele.grch38_chrom,
                    "pos": enriched_allele.grch38_pos,
                    "ref": enriched_allele.grch38_ref,
                    "alt": enriched_allele.grch38_alt,
                    "source": coordinate_source,
                },
                "clinvar_scv_count": len(clinvar_record.submissions) if clinvar_record else 0,
                "clinvar_all_pmids": cv_pmids,
                "hgmd_pmids": allele.hgmd_publications,
                "unioned_pmids": pmid_union,
                "gnomad_v4_1_status": gnomad_status,
                "gnomad_v4_1_error": gnomad_error,
                "population_frequency": population_frequency.model_dump(),
                "population_evidence_codes": [
                    item.code for item in evidence_items if item.category == "POPULATION"
                ],
                "literature_mode": literature.mode if literature else "unavailable",
                "literature_record_count": len(literature.records) if literature else 0,
                "literature_pmcids_considered": [
                    result.pmcid for result in slice_results if result.pmcid is not None
                ],
                "fulltext_statuses": [result.fetch_status for result in slice_results],
                "fulltext_allele_matched_count": sum(
                    len(result.allele_matched_hits) for result in slice_results
                ),
                "fulltext_conflicting_quarantined_count": sum(
                    len(result.conflicting_allele_hits) for result in slice_results
                ),
                "fulltext_conflicting_quarantined": [
                    {
                        "pmid": hit.pmid,
                        "pmcid": hit.pmcid,
                        "locator": hit.locator,
                        "matched_tokens": hit.matched_tokens,
                    }
                    for result in slice_results
                    for hit in result.conflicting_allele_hits
                ],
                "llm_execute_requested": config.execute_llm,
                "llm_receipt_statuses": llm_statuses,
                "llm_extraction_input_locators": extraction_locators,
                "local_matched_case_count": len(allele_cases),
                "pp4_held_count": len(held_pp4_by_allele.get(allele.allele_key, [])),
                "pp1_held_count": sum(
                    item.code.strip().upper() == "PP1"
                    for item in held_case_evidence_by_allele.get(allele.allele_key, [])
                ),
                "ps4_held_count": sum(
                    item.code.strip().upper() == "PS4"
                    for item in held_case_evidence_by_allele.get(allele.allele_key, [])
                ),
                "predictor_slice_found": predictor_scores.found if predictor_scores else None,
                "predictor_source_locator": predictor_scores.source_locator if predictor_scores else None,
                "predictor_scores": predictor_scores.model_dump() if predictor_scores else None,
                "predictor_evidence_codes": [
                    item.code
                    for item in evidence_items
                    if item.category == "COMPUTATIONAL" and item.source_type == "PREDICTOR"
                ],
            }
        )
        store.save_checkpoint(
            config.run_id,
            f"E2E_VARIANT_{len(variant_audit):04d}",
            "DONE",
            variant_audit[-1],
        )

    unique_local_cases: dict[str, CaseFamilyRecord] = {}
    for matched_cases in matched_local_cases_by_allele.values():
        for case in matched_cases:
            unique_local_cases[case.case_uid] = case
    all_cases = [*unique_local_cases.values(), *llm_cases]

    store.save_checkpoint(
        config.run_id,
        "E2E_RETRIEVAL_AND_EXTRACTION",
        "DONE",
        {
            "target_count": len(targets),
            "matched_local_case_count": len(unique_local_cases),
            "llm_case_count": len(llm_cases),
            "receipt_count": len(all_receipts),
        },
    )

    pipeline = VwfReassessmentPipeline(
        run_id=config.run_id,
        output_dir=config.output_dir,
        execution_mode="live_llm" if config.execute_llm else "deterministic",
    )
    input_files = [excel_path]
    if config.predictors_tsv is not None and config.predictors_tsv.is_file():
        input_files.append(config.predictors_tsv)
    if config.cohorts_dir is not None:
        input_files.extend(
            path
            for path in (
                config.cohorts_dir / "BRNO_AppendixA_2019.pdf",
                config.cohorts_dir / "HeartOfEurope_TableS1_2022.pdf",
            )
            if path.is_file()
        )

    # Keep only the latest receipt for each attempt key before serialization.
    latest_receipts = {receipt.call_key: receipt for receipt in all_receipts}
    all_receipts = list(latest_receipts.values())
    result = pipeline.run(
        targets=targets,
        cases=all_cases,
        input_files=input_files,
        receipts=all_receipts,
    )

    if held_pp4_by_allele or held_case_evidence_by_allele:
        for card in result.cards_06a:
            _apply_held_evidence_review(
                card,
                [
                    *held_pp4_by_allele.get(card.allele_key, []),
                    *held_case_evidence_by_allele.get(card.allele_key, []),
                ],
            )
        result.exported_files.update(
            export_deliverables(
                output_dir=config.output_dir,
                manifest=result.manifest,
                alleles=[target.allele for target in targets],
                cards_06a=result.cards_06a,
                cards_06b=result.cards_06b,
                receipts=all_receipts,
            )
        )

    review_path = config.output_dir / "review_conflict_log.json"
    _append_audit_review_entries(
        review_path,
        receipts=all_receipts,
        quarantined=quarantined_hits,
        verification_warnings=verification_warnings,
        held_evidence=[
            (allele_key, item)
            for mapping in (held_pp4_by_allele, held_case_evidence_by_allele)
            for allele_key, items in mapping.items()
            for item in items
        ],
    )

    if config.online and config.execute_llm:
        execution_mode = "full_live"
    elif config.online:
        execution_mode = "online_deterministic"
    elif config.execute_llm:
        execution_mode = "offline_with_live_llm"
    else:
        execution_mode = "offline_dry_run"

    summary = {
        "run_id": config.run_id,
        "execution_mode": execution_mode,
        "input_excel": excel_path.name,
        "selected_allele_count": len(cohort),
        "clinvar_scv_count_total": sum(row["clinvar_scv_count"] for row in variant_audit),
        "unioned_pmid_count_total": sum(len(row["unioned_pmids"]) for row in variant_audit),
        "fulltext_allele_matched_count_total": sum(
            row["fulltext_allele_matched_count"] for row in variant_audit
        ),
        "fulltext_conflicting_quarantined_count_total": sum(
            row["fulltext_conflicting_quarantined_count"] for row in variant_audit
        ),
        "local_case_count": len(unique_local_cases),
        "local_cross_paper_overlap_count": len(overlap_rows),
        "receipt_status_counts": {
            status: sum(receipt.status == status for receipt in all_receipts)
            for status in (
                "COMPLETE",
                "DRY_RUN",
                "SKIPPED_NO_INPUT",
                "TECHNICAL_UNSCORED",
                "SCHEMA_REJECTED",
                "QUOTA_BLOCKED",
            )
        },
        "technical_warning_count": sum(
            receipt.status in {"TECHNICAL_UNSCORED", "SCHEMA_REJECTED", "QUOTA_BLOCKED"}
            for receipt in all_receipts
        ),
        "pp4_held_count_total": sum(len(items) for items in held_pp4_by_allele.values()),
        "pp1_held_count_total": sum(
            item.code.strip().upper() == "PP1"
            for items in held_case_evidence_by_allele.values()
            for item in items
        ),
        "ps4_held_count_total": sum(
            item.code.strip().upper() == "PS4"
            for items in held_case_evidence_by_allele.values()
            for item in items
        ),
        "shared_cache_path": str(config.shared_cache_db) if config.shared_cache_db else None,
        "shared_cache_imported_entries": imported_cache_entries,
        "shared_cache_hits": store.shared_cache_hits,
        "backfill_source_dirs": [str(path) for path in config.backfill_failed_from],
        "predictor_slice_status": predictor_slice_status,
        "predictor_slice_path": str(config.predictors_tsv) if config.predictors_tsv else None,
        "fulltext_negative_cache_reuse_count": fulltext_negative_cache_reuse_count,
        "llm_batch_quota_blocked": batch_quota_blocked,
        "llm_batch_short_circuited_count": sum(
            receipt.error_code == "BATCH_SHORT_CIRCUITED_AFTER_QUOTA_BLOCK"
            for receipt in all_receipts
        ),
        "llm_quota_block_call_key": batch_quota_block_call_key,
        "verification_warning_count": len(verification_warnings),
        "candidate_upgrade_count": sum(card.candidate_class in {"P", "LP"} for card in result.cards_06a),
        "variants": variant_audit,
        "cohort_overlaps": overlap_rows,
        "warnings": warnings,
    }
    summary_path = config.output_dir / "e2e_audit_summary.json"
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    result.exported_files["e2e_audit_summary.json"] = summary_path

    predictor_metadata = {
        "predictor_slice_status": predictor_slice_status,
        "predictor_slice_path": str(config.predictors_tsv) if config.predictors_tsv else None,
    }
    manifest_path = config.output_dir / "manifest.json"
    manifest_data = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest_data.update(predictor_metadata)
    manifest_path.write_text(json.dumps(manifest_data, ensure_ascii=False, indent=2), encoding="utf-8")

    report_path = config.output_dir / "pilot_summary_report.json"
    report_data = json.loads(report_path.read_text(encoding="utf-8"))
    report_data.update(predictor_metadata)
    report_path.write_text(json.dumps(report_data, ensure_ascii=False, indent=2), encoding="utf-8")
    markdown_path = config.output_dir / "pilot_summary_report.md"
    if markdown_path.is_file():
        with markdown_path.open("a", encoding="utf-8") as report_file:
            report_file.write(f"\nPredictor slice status: {predictor_slice_status}\n")
            if config.predictors_tsv is None:
                report_file.write("Reason: no local predictor slice was configured.\n")
    return result
