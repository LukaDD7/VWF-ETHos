"""Command-line entrypoint for VWF/VWD Variant & Subtyping Agent."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .excel_ingest import (
    load_clinvar_hgmd_merge,
    select_pilot_vus_cohort,
    summarize_merge_cohort,
)
from .schemas import DiseaseSubtypeScope, EvidenceItem, InheritanceMode
from .state_machine import AssessmentTarget, VwfReassessmentPipeline


def _infer_scope_from_allele(hgmd_disease: str | None) -> tuple[DiseaseSubtypeScope, InheritanceMode]:
    """Conservative default scope from database hint (non-binding; 1/3 stays generic)."""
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


def cmd_inspect_merge(args: argparse.Namespace) -> int:
    excel_path = Path(args.excel)
    alleles = load_clinvar_hgmd_merge(excel_path)
    summary = summarize_merge_cohort(alleles)
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


def cmd_run_pilot(args: argparse.Namespace) -> int:
    excel_path = Path(args.excel)
    output_dir = Path(args.output_dir)
    alleles = load_clinvar_hgmd_merge(excel_path)
    cohort = select_pilot_vus_cohort(
        alleles,
        exon_filter=args.exon if args.exon > 0 else None,
        require_hgmd_dm=args.hgmd_dm_only,
        limit=args.limit,
    )

    targets: list[AssessmentTarget] = []
    for a in cohort:
        scope, moi = _infer_scope_from_allele(a.hgmd_disease)
        items: list[EvidenceItem] = []
        if a.hgmd_tag in {"DM", "DM?"}:
            items.append(
                EvidenceItem(
                    evidence_id=f"HGMD_REF_{a.allele_key}",
                    allele_key=a.allele_key,
                    category="DATABASE_LABEL",
                    code=f"HGMD_{a.hgmd_tag}",
                    direction="PATHOGENIC",
                    strength="SUPPORTING",
                    dedup_entity_key=f"HGMD:{a.allele_key}",
                    source_type="HGMD_ENTRY",
                    source_pmid=a.hgmd_publications[0] if a.hgmd_publications else None,
                    source_locator=f"Clinvar_HGMD_merge:{a.canonical_hgvs_c or a.raw_hgvs_c}",
                    is_database_label_only=True,
                )
            )
        targets.append(
            AssessmentTarget(
                allele=a,
                disease_subtype=scope,
                inheritance_mode=moi,
                evidence_items=items,
            )
        )

    pipeline = VwfReassessmentPipeline(
        run_id=args.run_id,
        output_dir=output_dir,
        execution_mode="deterministic",
    )
    res = pipeline.run(targets=targets, cases=[], input_files=[excel_path])
    print(
        json.dumps(
            {
                "run_id": res.manifest.run_id,
                "n_alleles": res.manifest.n_alleles,
                "n_06a_cards": res.manifest.n_06a_cards,
                "exported_files": {k: str(v) for k, v in res.exported_files.items()},
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0


def cmd_search_lit(args: argparse.Namespace) -> int:
    from .adapters.literature import LiteratureRetriever
    from .store import CheckpointStore

    raw_params: dict[str, object] = {"gene_symbol": "VWF", "max_results": args.max_results}
    if args.rsid:
        raw_params["rsid"] = args.rsid
    if args.hgvs_c:
        raw_params["hgvs_c"] = args.hgvs_c
    if args.hgvs_p:
        raw_params["hgvs_p"] = args.hgvs_p
    if args.protein_short:
        raw_params["protein_short"] = args.protein_short
    if args.legacy_protein:
        raw_params["legacy_mature_protein"] = args.legacy_protein
        raw_params["legacy_offset_verified"] = args.legacy_verified
    if args.pmids:
        raw_params["pmids"] = [p.strip() for p in args.pmids.split(",") if p.strip()]
    if args.free_text:
        raw_params["free_text"] = args.free_text

    store = CheckpointStore(Path(args.cache_db)) if args.cache_db else None
    retriever = LiteratureRetriever(store=store)
    res = retriever.retrieve(raw_params, online=args.online)
    print(json.dumps(res.model_dump(), ensure_ascii=False, indent=2))
    return 0 if res.ok else 2


def cmd_run_lit_pilot(args: argparse.Namespace) -> int:
    from .adapters.literature import LiteratureRetriever
    from .adapters.query_contract import build_query_from_allele
    from .store import CheckpointStore

    excel_path = Path(args.excel)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    store = CheckpointStore(out_dir / "lit_cache.sqlite3")
    retriever = LiteratureRetriever(store=store)

    alleles = load_clinvar_hgmd_merge(excel_path)
    cohort = select_pilot_vus_cohort(
        alleles,
        exon_filter=args.exon if args.exon > 0 else None,
        require_hgmd_dm=args.hgmd_dm_only,
        limit=args.limit,
    )

    results_summary: list[dict[str, object]] = []
    for a in cohort:
        raw_params = build_query_from_allele(a, max_results=args.max_results)
        batch = retriever.retrieve(raw_params, allele=a, online=args.online)
        matched = [r for r in batch.records if r.allele_match_verdict == "ALLELE_MATCHED"]
        conflicting = [r for r in batch.records if r.allele_match_verdict == "CONFLICTING_ALLELE_DETECTED"]
        needs_ft = [r for r in batch.records if r.allele_match_verdict == "NEEDS_FULLTEXT_CHECK"]
        results_summary.append(
            {
                "allele_key": a.allele_key,
                "hgvs_c": a.canonical_hgvs_c,
                "hgvs_p": a.canonical_hgvs_p,
                "rsid": a.rsid,
                "clinvar_vcv": a.clinvar_vcv,
                "hgmd_tag": a.hgmd_tag,
                "hgmd_disease": a.hgmd_disease,
                "hgmd_pmids": a.hgmd_publications,
                "mode": batch.mode,
                "ok": batch.ok,
                "pubmed_query": batch.pubmed_query_compiled,
                "total_records": len(batch.records),
                "allele_matched_count": len(matched),
                "conflicting_allele_count": len(conflicting),
                "needs_fulltext_check_count": len(needs_ft),
                "fulltext_xml_available_count": sum(1 for r in batch.records if r.fulltext_xml_available),
                "warnings": batch.warnings,
                "records": [r.model_dump() for r in batch.records],
            }
        )

    out_json = out_dir / "live_literature_pilot.json"
    out_json.write_text(json.dumps(results_summary, ensure_ascii=False, indent=2), encoding="utf-8")

    compact = [
        {
            "hgvs_c": x["hgvs_c"],
            "hgvs_p": x["hgvs_p"],
            "rsid": x["rsid"],
            "hgmd_tag": x["hgmd_tag"],
            "hgmd_pmids": x["hgmd_pmids"],
            "total_records": x["total_records"],
            "allele_matched": x["allele_matched_count"],
            "conflicting_allele": x["conflicting_allele_count"],
            "needs_fulltext": x["needs_fulltext_check_count"],
            "fulltext_xml": x["fulltext_xml_available_count"],
            "warnings": x["warnings"],
        }
        for x in results_summary
    ]
    print(json.dumps({"api_key_detected": bool(retriever.api_key), "output_json": str(out_json), "variants": compact}, ensure_ascii=False, indent=2))
    return 0


def cmd_slice_fulltext_pilot(args: argparse.Namespace) -> int:
    from .adapters.fulltext_slicer import (
        FullTextSliceResult,
        build_traceable_literature_clues,
        fetch_epmc_fulltext_xml,
        slice_fulltext_xml_for_allele,
    )
    from .store import CheckpointStore

    excel_path = Path(args.excel)
    lit_json = Path(args.lit_json)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    store = CheckpointStore(out_dir / "lit_cache.sqlite3")

    alleles_by_key = {a.allele_key: a for a in load_clinvar_hgmd_merge(excel_path)}
    lit_rows = json.loads(lit_json.read_text(encoding="utf-8"))

    all_slice_dump: list[dict[str, object]] = []
    targets: list[AssessmentTarget] = []

    for row in lit_rows:
        akey = row["allele_key"]
        allele = alleles_by_key.get(akey)
        if allele is None:
            continue
        scope, moi = _infer_scope_from_allele(allele.hgmd_disease)

        oa_records = [r for r in row.get("records", []) if r.get("fulltext_xml_available") and r.get("pmcid")]
        slice_results: list[FullTextSliceResult] = []
        for rec in oa_records[: args.max_pmcids_per_variant]:
            pmcid = str(rec["pmcid"])
            pmid = str(rec["pmid"])
            xml_text, status, err = fetch_epmc_fulltext_xml(pmcid, store=store, online=args.online)
            if xml_text is not None:
                sr = slice_fulltext_xml_for_allele(xml_text, allele=allele, pmid=pmid, pmcid=pmcid)
            else:
                sr = FullTextSliceResult(
                    pmid=pmid,
                    pmcid=pmcid,
                    allele_key=allele.allele_key,
                    fetch_status=status,  # type: ignore[arg-type]
                    error_message=err,
                )
            slice_results.append(sr)

        clues = build_traceable_literature_clues(allele, slice_results)
        targets.append(
            AssessmentTarget(
                allele=allele,
                disease_subtype=scope,
                inheritance_mode=moi,
                evidence_items=clues,
            )
        )
        all_slice_dump.append(
            {
                "allele_key": allele.allele_key,
                "hgvs_c": allele.canonical_hgvs_c,
                "hgvs_p": allele.canonical_hgvs_p,
                "rsid": allele.rsid,
                "pmcids_checked": [s.pmcid for s in slice_results],
                "total_allele_matched_hits": sum(len(s.allele_matched_hits) for s in slice_results),
                "total_conflicting_allele_hits": sum(len(s.conflicting_allele_hits) for s in slice_results),
                "slices": [s.model_dump() for s in slice_results],
            }
        )

    slices_path = out_dir / "fulltext_slices.json"
    slices_path.write_text(json.dumps(all_slice_dump, ensure_ascii=False, indent=2), encoding="utf-8")

    pipeline = VwfReassessmentPipeline(
        run_id=args.run_id,
        output_dir=out_dir,
        execution_mode="deterministic",
    )
    res = pipeline.run(targets=targets, cases=[], input_files=[excel_path, lit_json])

    compact = [
        {
            "hgvs_c": x["hgvs_c"],
            "hgvs_p": x["hgvs_p"],
            "rsid": x["rsid"],
            "pmcids_checked": x["pmcids_checked"],
            "allele_matched_hits": x["total_allele_matched_hits"],
            "conflicting_allele_hits": x["total_conflicting_allele_hits"],
        }
        for x in all_slice_dump
    ]
    print(
        json.dumps(
            {
                "run_id": res.manifest.run_id,
                "slices_json": str(slices_path),
                "exported_files": {k: str(v) for k, v in res.exported_files.items()},
                "summary": compact,
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0


def cmd_enrich_clinvar_gnomad(args: argparse.Namespace) -> int:
    from .adapters.clinvar_gnomad import (
        ClinVarAdapter,
        ClinVarClient,
        GnomadClient,
        build_population_evidence_items,
    )
    from .rules_06a import select_rule_set
    from .store import CheckpointStore

    excel_path = Path(args.excel)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    store = CheckpointStore(out_dir / "clinvar_gnomad_cache.sqlite3")

    alleles = load_clinvar_hgmd_merge(excel_path)
    cohort = select_pilot_vus_cohort(
        alleles,
        exon_filter=args.exon if args.exon > 0 else None,
        require_hgmd_dm=args.hgmd_dm_only,
        limit=args.limit,
    )

    cv_client = ClinVarClient(store=store)
    gn_client = GnomadClient(store=store)

    enrichment_dump: list[dict[str, object]] = []
    targets: list[AssessmentTarget] = []

    for allele in cohort:
        scope, moi = _infer_scope_from_allele(allele.hgmd_disease)
        rule_set_id, _, _ = select_rule_set(scope, moi)

        cv_rec = cv_client.fetch_for_allele(allele, online=args.online)
        pop_freq, gn_status, gn_err = gn_client.fetch_for_allele(allele, online=args.online)
        enriched_allele = allele.model_copy(update={"population_freq": pop_freq})

        items: list[EvidenceItem] = []
        items.extend(ClinVarAdapter.to_reference_evidence(cv_rec, enriched_allele))
        items.extend(build_population_evidence_items(enriched_allele, rule_set_id=rule_set_id))

        targets.append(
            AssessmentTarget(
                allele=enriched_allele,
                disease_subtype=scope,
                inheritance_mode=moi,
                evidence_items=items,
            )
        )
        enrichment_dump.append(
            {
                "allele_key": enriched_allele.allele_key,
                "hgvs_c": enriched_allele.canonical_hgvs_c,
                "hgvs_p": enriched_allele.canonical_hgvs_p,
                "rsid": enriched_allele.rsid,
                "in_vwfp1_region": enriched_allele.in_vwfp1_homologous_region,
                "disease_subtype": scope,
                "rule_set_id": rule_set_id,
                "clinvar": cv_rec.model_dump(),
                "gnomad_status": gn_status,
                "gnomad_error": gn_err,
                "population_freq": pop_freq.model_dump(),
                "population_evidence_codes": [
                    f"{i.code}({i.strength})" for i in items if i.category == "POPULATION"
                ],
            }
        )

    enrich_path = out_dir / "clinvar_gnomad_enrichment.json"
    enrich_path.write_text(json.dumps(enrichment_dump, ensure_ascii=False, indent=2), encoding="utf-8")

    pipeline = VwfReassessmentPipeline(
        run_id=args.run_id,
        output_dir=out_dir,
        execution_mode="deterministic",
    )
    res = pipeline.run(targets=targets, cases=[], input_files=[excel_path])

    compact = [
        {
            "hgvs_c": x["hgvs_c"],
            "hgvs_p": x["hgvs_p"],
            "rule_set": x["rule_set_id"],
            "clinvar_status": x["clinvar"]["fetch_status"],  # type: ignore[index]
            "clinvar_vcv": x["clinvar"]["vcv_accession"],  # type: ignore[index]
            "clinvar_class": x["clinvar"]["germline_classification"],  # type: ignore[index]
            "clinvar_scvs": len(x["clinvar"]["submissions"]),  # type: ignore[index]
            "clinvar_conflict": x["clinvar"]["conflict_breakdown"],  # type: ignore[index]
            "clinvar_pmids": len(x["clinvar"]["all_pmids"]),  # type: ignore[index]
            "gnomad_status": x["gnomad_status"],
            "gnomad_ac": x["population_freq"]["ac"],  # type: ignore[index]
            "gnomad_an": x["population_freq"]["an"],  # type: ignore[index]
            "gnomad_af": x["population_freq"]["af"],  # type: ignore[index]
            "gnomad_grpmax": x["population_freq"]["grpmax_af"],  # type: ignore[index]
            "gnomad_cov": x["population_freq"]["mean_coverage"],  # type: ignore[index]
            "cov_ok": x["population_freq"]["coverage_adequate"],  # type: ignore[index]
            "pop_codes": x["population_evidence_codes"],
        }
        for x in enrichment_dump
    ]
    print(
        json.dumps(
            {
                "run_id": res.manifest.run_id,
                "enrichment_json": str(enrich_path),
                "exported_files": {k: str(v) for k, v in res.exported_files.items()},
                "variants": compact,
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0


def cmd_run_e2e(args: argparse.Namespace) -> int:
    from .orchestrator import EndToEndConfig, run_end_to_end_pilot

    result = run_end_to_end_pilot(
        EndToEndConfig(
            excel=Path(args.excel),
            output_dir=Path(args.output_dir),
            run_id=args.run_id,
            exon=args.exon if args.exon > 0 else None,
            hgmd_dm_only=args.hgmd_dm_only,
            limit=args.limit,
            max_pmcids_per_variant=args.max_pmcids_per_variant,
            cohorts_dir=Path(args.cohorts_dir) if args.cohorts_dir else None,
            predictors_tsv=Path(args.predictors_tsv) if args.predictors_tsv else None,
            online=args.online,
            execute_llm=args.execute_llm,
            env_file=Path(args.env_file) if args.env_file else None,
            shared_cache_db=Path(args.shared_cache_db) if args.shared_cache_db else None,
            backfill_failed_from=[Path(path) for path in args.backfill_failed_from],
        )
    )
    print(
        json.dumps(
            {
                "run_id": result.manifest.run_id,
                "n_alleles": result.manifest.n_alleles,
                "n_cases": result.manifest.n_cases,
                "candidate_upgrades": sum(
                    card.candidate_class in {"P", "LP"} for card in result.cards_06a
                ),
                "exported_files": {key: str(path) for key, path in result.exported_files.items()},
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(
        prog="vwf-agent",
        description="VWF/VWD Variant Pathogenicity (06A) & Case Subtyping (06B) Agent",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_ins = sub.add_parser("inspect-merge", help="Summarize Clinvar_HGMD_merge workbook")
    p_ins.add_argument("--excel", required=True, help="Path to Clinvar_HGMD_merge .xlsx")
    p_ins.set_defaults(func=cmd_inspect_merge)

    p_run = sub.add_parser("run-pilot", help="Run deterministic baseline pilot on merge workbook")
    p_run.add_argument("--excel", required=True, help="Path to Clinvar_HGMD_merge .xlsx")
    p_run.add_argument("--output-dir", required=True, help="Output directory for deliverables")
    p_run.add_argument("--run-id", default="pilot-exon28-v01", help="Run identifier")
    p_run.add_argument("--exon", type=int, default=28, help="Filter exon (0 for all exons)")
    p_run.add_argument("--hgmd-dm-only", action="store_true", help="Restrict to HGMD DM/DM?")
    p_run.add_argument("--limit", type=int, default=100, help="Max pilot variants")
    p_run.set_defaults(func=cmd_run_pilot)

    p_lit = sub.add_parser(
        "search-lit",
        help="Strict variant-anchored PubMed/Europe PMC retrieval with self-correction feedback",
    )
    p_lit.add_argument("--rsid", default=None, help="Standard rsID (e.g. rs61749370)")
    p_lit.add_argument("--hgvs-c", default=None, help="Canonical cDNA HGVS (e.g. c.3797C>T)")
    p_lit.add_argument("--hgvs-p", default=None, help="Canonical 3-letter protein HGVS (e.g. p.Pro1266Leu)")
    p_lit.add_argument("--protein-short", default=None, help="1-letter protein shorthand (e.g. P1266L)")
    p_lit.add_argument("--legacy-protein", default=None, help="Verified legacy mature-protein name (e.g. Pro503Leu)")
    p_lit.add_argument("--legacy-verified", action="store_true", help="Confirm +763 legacy offset was verified")
    p_lit.add_argument("--pmids", default=None, help="Comma-separated PMIDs (e.g. from HGMD Publication)")
    p_lit.add_argument("--free-text", default=None, help="(Forbidden) Triggers validation rejection & feedback")
    p_lit.add_argument("--max-results", type=int, default=25)
    p_lit.add_argument("--cache-db", default=None, help="Optional SQLite cache path")
    p_lit.add_argument("--online", action="store_true", help="Execute live HTTP queries (default: dry-run)")
    p_lit.set_defaults(func=cmd_search_lit)

    p_lp = sub.add_parser(
        "run-lit-pilot",
        help="Run variant-anchored PubMed/Europe PMC retrieval on pilot cohort from merge workbook",
    )
    p_lp.add_argument("--excel", required=True, help="Path to Clinvar_HGMD_merge .xlsx")
    p_lp.add_argument("--output-dir", required=True, help="Output directory for retrieval results & cache")
    p_lp.add_argument("--exon", type=int, default=28, help="Filter exon (0 for all exons)")
    p_lp.add_argument("--hgmd-dm-only", action="store_true", help="Restrict to HGMD DM/DM?")
    p_lp.add_argument("--limit", type=int, default=5, help="Number of pilot variants")
    p_lp.add_argument("--max-results", type=int, default=15, help="Max records per platform")
    p_lp.add_argument("--online", action="store_true", help="Execute live HTTP queries")
    p_lp.set_defaults(func=cmd_run_lit_pilot)

    p_ft = sub.add_parser(
        "slice-fulltext-pilot",
        help="Fetch Europe PMC fullTextXML, slice allele-matched paragraphs/tables, and generate 06A cards",
    )
    p_ft.add_argument("--excel", required=True, help="Path to Clinvar_HGMD_merge .xlsx")
    p_ft.add_argument("--lit-json", required=True, help="Path to live_literature_pilot.json")
    p_ft.add_argument("--output-dir", required=True, help="Output directory for slices & 06A cards")
    p_ft.add_argument("--run-id", default="pilot-exon28-fulltext-v01")
    p_ft.add_argument("--max-pmcids-per-variant", type=int, default=5)
    p_ft.add_argument("--online", action="store_true", help="Fetch uncached fullTextXML from Europe PMC")
    p_ft.set_defaults(func=cmd_slice_fulltext_pilot)

    p_cg = sub.add_parser(
        "enrich-clinvar-gnomad",
        help="Fetch live ClinVar VCV XML & gnomAD v4.1 GraphQL (freq + coverage) and run 06A",
    )
    p_cg.add_argument("--excel", required=True, help="Path to Clinvar_HGMD_merge .xlsx")
    p_cg.add_argument("--output-dir", required=True, help="Output directory for enrichment & 06A cards")
    p_cg.add_argument("--run-id", default="pilot-exon28-clinvar-gnomad-v01")
    p_cg.add_argument("--exon", type=int, default=28, help="Filter exon (0 for all exons)")
    p_cg.add_argument("--hgmd-dm-only", action="store_true", help="Restrict to HGMD DM/DM?")
    p_cg.add_argument("--limit", type=int, default=5, help="Number of pilot variants")
    p_cg.add_argument("--online", action="store_true", help="Execute live ClinVar + gnomAD v4 queries")
    p_cg.set_defaults(func=cmd_enrich_clinvar_gnomad)

    p_e2e = sub.add_parser(
        "run-e2e",
        help="Run the resumable Phase 3 cohort-to-deliverables pilot",
    )
    p_e2e.add_argument("--excel", required=True, help="Path to Clinvar_HGMD_merge .xlsx")
    p_e2e.add_argument("--output-dir", required=True, help="Output directory for the E2E run")
    p_e2e.add_argument("--run-id", default="pilot-exon28-e2e-v01")
    p_e2e.add_argument("--exon", type=int, default=28, help="Filter exon (0 for all exons)")
    p_e2e.add_argument("--hgmd-dm-only", action="store_true", help="Restrict to HGMD DM/DM?")
    p_e2e.add_argument("--limit", type=int, default=5, help="Max pilot variants")
    p_e2e.add_argument("--max-pmcids-per-variant", type=int, default=5)
    p_e2e.add_argument("--cohorts-dir", default="data/cohorts", help="Directory containing the two cohort PDFs")
    p_e2e.add_argument("--predictors-tsv", default=None, help="Optional local predictor CSV or TSV")
    p_e2e.add_argument("--online", action="store_true", help="Execute ClinVar, gnomAD, literature, and full-text HTTP")
    p_e2e.add_argument("--execute-llm", action="store_true", help="Enable the isolated LLM extraction calls")
    p_e2e.add_argument("--env-file", default=None, help="Optional .env file loaded without overriding shell vars")
    p_e2e.add_argument(
        "--shared-cache-db",
        default="data/cache/vwf_source_cache.sqlite3",
        help="Shared successful source-response cache",
    )
    p_e2e.add_argument(
        "--backfill-failed-from",
        action="append",
        default=[],
        help="Import successful cache entries from a previous run output before retrying misses",
    )
    p_e2e.set_defaults(func=cmd_run_e2e)

    args = parser.parse_args()
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
