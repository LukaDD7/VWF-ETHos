# Codex Implementation Spec — VWF/VWD Variant Pathogenicity (06A) & Subtyping (06B) Agent (Phase 3)

**Repo Root**: `/Users/lucachangretta/Agent_Workspace/VWF-Variant-Agent`  
**Python Runtime**: `/opt/homebrew/bin/python3` (Python 3.14.3, `pydantic 2.13.4`, `pytest 9.0.3`, `openai 2.37.0`; stdlib-first, no LangChain / LangGraph / DashScope)  
**Role Split**: Planning & Audit (Human + Gemini) -> Implementation (Codex) -> Audit Sign-off before any full-cohort API execution.

---

## 1. Verified Baseline (Do Not Break)

All Phase 1 + Phase 2 modules are implemented, live-verified on 5 real Exon 28 (`ClinVar VUS + HGMD DM/DM?`) variants, and passing **23/23 `pytest` tests** (`PYTHONPATH=src /opt/homebrew/bin/python3 -m pytest -v`).

| Module | Role | Status |
| :--- | :--- | :--- |
| `src/vwf_agent/schemas.py` | Strict `Wire(ConfigDict(extra="forbid"))` Pydantic v2 schemas (`NormalizedAllele`, `EvidenceItem`, `CaseFamilyRecord`, `PathogenicityCard06A`, `CaseSubtypeCard06B`, `TechnicalCallReceipt`, `GatewayRouteSpec`) | Frozen |
| `src/vwf_agent/normalize.py` | GRCh38 / `NM_000552.5` normalization, `+763` legacy mature-protein mapping, Exons 23–34 `VWFP1` tagging | Frozen |
| `src/vwf_agent/rules_06a.py` | Pure deterministic 06A engine (`CLINGEN_VWD_GN081_V1_0`, `CLINGEN_VWD_GN090_V1_0`, `ACMG_AMP_2015_GENERIC`, Tavtigian 2020 auxiliary) | **DO NOT MODIFY** |
| `src/vwf_agent/rules_06b.py` | Pure deterministic 06B engine (ASH/ISTH/NHF/WFH 2021 VWD diagnostic guideline thresholds) | **DO NOT MODIFY** |
| `src/vwf_agent/adapters/query_contract.py` | Strict variant-identifier PubMed/Europe PMC query validator + actionable self-correction feedback + `classify_allele_hit()` | Frozen |
| `src/vwf_agent/adapters/literature.py` | Live PubMed + Europe PMC retriever with SQLite cache | Frozen |
| `src/vwf_agent/adapters/fulltext_slicer.py` | Europe PMC `/{PMCID}/fullTextXML` JATS slicer (12s deadline, 5 MB cap, allele conflict quarantine) | Frozen |
| `src/vwf_agent/adapters/clinvar_gnomad.py` | Live `ClinVarClient` (VCV XML + SCV conflict breakdown + PMIDs), `GnomadClient` (v4.1 GraphQL exome+genome joint + GRCh38 site coverage), `build_population_evidence_items()` with verified ClinGen VCEP v1.0 cutoffs (`GN081`: BA1>0.1, BS1>0.01, PM2<0.0001; `GN090`: BA1>0.1, BS1>0.01, PM2<0.005) | Frozen |
| `src/vwf_agent/adapters/local_cohorts.py` | BRNO Appendix A & Heart of Europe Table S1 text parsers + overlap detector | Extend in WP-3 |
| `src/vwf_agent/llm_extractor.py` | Isolated LLM extractor (`DRY_RUN` default, SHA-256 receipts, DashScope ban) + `deduplicate_cases()` | Extend in WP-2 |
| `src/vwf_agent/state_machine.py` | 6-stage SQLite-checkpointed `VwfReassessmentPipeline` | Frozen |
| `src/vwf_agent/reporter.py` | Exports 4 deliverables (`variant_evidence_cards`, `case_family_evidence_table`, `review_conflict_log`, `pilot_summary_report`) + `manifest.json` + `receipts.json` | Frozen |

---

## 2. Hard Invariants & Non-Negotiable Constraints

Codex **MUST** obey every rule below; violating any rule fails audit immediately:

1. **Deterministic / Semantic Boundary**:
   - LLM **NEVER** computes ACMG/ClinGen pathogenicity classifications, Tavtigian points, or 06B VWD subtypes.
   - LLM **ONLY** extracts candidate `EvidenceItem` and `CaseFamilyRecord` objects from verified, allele-matched primary text passages (`ALLELE_MATCHED`), grounded in verbatim quotes and exact locators.
2. **Scope Exclusion**:
   - Pathogenic/LP **downgrade** workflows remain **out of scope** for Phase 3. Focus strictly on ClinVar VUS reassessment (06A) and VWD case subtyping (06B).
3. **No Silent Fallbacks / No Synthetic Fabrication**:
   - Default mode for all network and LLM entrypoints is **`DRY_RUN`** (`--online` required for HTTP APIs; `--execute-llm` required for live LLM calls).
   - Never silently substitute mock data, default scores, or empty strings when an API or LLM call fails; always record `TECHNICAL_UNSCORED` / `SCHEMA_REJECTED` / `HTTP_UNAVAILABLE` in `receipts.json` and `review_conflict_log.json`.
4. **API & Security Policy**:
   - **DashScope is strictly prohibited** (retain hard `ValueError` on any `dashscope` base URL).
   - Never hardcode API keys or secrets; load strictly from environment variables (or optional `.env` file without overriding already-set shell vars).
5. **Allele Isolation & Anti-Hallucination**:
   - Passages tagged `CONFLICTING_ALLELE_DETECTED` (e.g., `c.3797C>T` when evaluating `c.3797C>A` under `rs61749370`) **MUST NEVER** be passed to the LLM extractor for the target allele.
   - Database labels (`ClinVar SCV`, `HGMD DM/DM?`, `FULLTEXT_ALLELE_MENTION`) **MUST NEVER** be converted into scoring ACMG criteria without primary case/assay extraction.
6. **Lean Dependency Footprint**:
   - Do **not** add LangChain, LangGraph, CrewAI, or heavy ORM frameworks. Stick to Python stdlib + existing `pydantic`, `openai`, `pytest`.

---

## 3. Phase 3 Work Packages

### WP-1: Unified End-to-End Orchestrator & `.env` Support

**Files to create / edit**:
- Create `src/vwf_agent/env_loader.py`
- Create `src/vwf_agent/orchestrator.py`
- Update `src/vwf_agent/cli.py` (add `run-e2e` subcommand)

**Exact requirements**:
1. **`env_loader.py`**:
   - Implement `load_dotenv_if_present(env_path: Path | None = None) -> list[str]` using pure Python stdlib (parse `KEY=VALUE`, strip surrounding quotes, skip comments/blank lines, **never overwrite** keys already in `os.environ`).
   - Support reading `NCBI_API_KEY` / `PUBMED_API_KEY`, `VWF_LLM_BASE_URL`, `VWF_LLM_MODEL`, `VWF_LLM_API_KEY_ENV` (default `BOYU_API_KEY` or `OPENAI_API_KEY`).
   - Return only the list of loaded key **names** (never log values).
2. **`orchestrator.py`**:
   - Implement `EndToEndConfig(Wire)` and `run_end_to_end_pilot(config: EndToEndConfig) -> PipelineResult` chaining all stages into one resumable SQLite-backed run:
     1. **Ingest**: Load cohort from `Clinvar_HGMD_merge` Excel (`exon`, `hgmd_dm_only`, `limit`).
     2. **ClinVar + gnomAD v4.1**: Run `ClinVarClient` + `GnomadClient` -> attach `PopulationFrequency` to each `NormalizedAllele` -> collect ClinVar SCV reference clues + `build_population_evidence_items()` + **union of HGMD `Publication` PMIDs and ClinVar `all_pmids`**.
     3. **Literature Retrieval**: Build strict variant-anchored query via `build_query_from_allele()` with the unioned PMIDs -> run `LiteratureRetriever` (enforcing `query_contract.py`).
     4. **Full-Text XML Slicing**: For OA PMCIDs (`max_pmcids_per_variant`), run `fetch_epmc_fulltext_xml()` + `slice_fulltext_xml_for_allele()`. Keep `allele_matched_hits` for extraction; quarantine `conflicting_allele_hits` into audit log only.
     5. **Local Cohort & Predictor Enrichment** (WP-3): Match local BRNO / Heart of Europe cases and optional local REVEL/SpliceAI slice.
     6. **Isolated LLM Extraction** (WP-2): Only on `ALLELE_MATCHED` full-text passages; default `execute_llm=False` (`DRY_RUN` receipts recorded).
     7. **Deterministic 06A + 06B + Export**: Run `VwfReassessmentPipeline.run()` and write `e2e_audit_summary.json` alongside the 4 standard deliverables.
3. **CLI (`run-e2e`)**:
   - Flags: `--excel`, `--output-dir`, `--run-id`, `--exon`, `--hgmd-dm-only`, `--limit`, `--max-pmcids-per-variant`, `--cohorts-dir`, `--predictors-tsv`, `--online`, `--execute-llm`, `--env-file`.
   - Must work end-to-end in 3 clean modes:
     - Offline dry-run (`--online` off, `--execute-llm` off)
     - Online retrieval + deterministic scoring (`--online`, `--execute-llm` off)
     - Full live (`--online --execute-llm`)

---

### WP-2: Productionize Isolated LLM Extractor with Verbatim Verification & Bounded Repair

**Files to edit**:
- `src/vwf_agent/llm_extractor.py`

**Exact requirements**:
1. **Strict Prompt + Schema Contract**:
   - Provide the exact JSON schema of `ExtractionBundle` (derived from `ExtractionBundle.model_json_schema()`) in the system prompt so the model emits valid `Wire(extra="forbid")` JSON.
   - Explicitly instruct the model:
     - Extract ONLY primary patient/family observations (`CaseFamilyRecord` with exact lab values, units, ratios, multimer results, zygosity, phase) and primary functional/segregation/case-level `EvidenceItem`s (`PS3`, `PS4`, `PP1`, `PP4`, `PM3`, `BS4`, etc.).
     - **NEVER** emit `BA1`, `BS1`, `PM2`, `PP3`, `BP4`, or `DATABASE_LABEL` (those are owned by deterministic adapters).
     - Copy exact verbatim supporting text from `passage_text` into `verbatim_quote` and exact `source_locator` from the input slice.
2. **Deterministic Post-Extraction Verifier (`verify_extraction_bundle`)**:
   - Implement `verify_extraction_bundle(bundle: ExtractionBundle, *, target_allele_key: str, passage_text: str, source_locator: str) -> tuple[ExtractionBundle, list[str]]`:
     - Drop and record rejection warning for any `EvidenceItem` where:
       - `item.allele_key != target_allele_key`
       - `item.code.upper()` is owned by deterministic adapters (`BA1`, `BS1`, `PM2`, `PM2_SUPPORTING`, `PP3`, `BP4`) or `item.category == "DATABASE_LABEL"`
       - `item.verbatim_quote` is empty OR a normalized-whitespace substring check fails to match `passage_text` (allow minor punctuation/whitespace normalization, but require >= 60% contiguous token overlap or exact normalized substring so fabricated quotes are caught!)
     - Drop and record rejection warning for any `CaseFamilyRecord` missing `case_uid` or `source_pmid` or whose `allele_keys` does not include `target_allele_key`.
     - Stamp verified `source_locator` if missing from individual items.
3. **Bounded Schema-Repair Retry (`max_retries: int = 1`)**:
   - If the first LLM response fails `ExtractionBundle.model_validate_json()`, perform **at most 1** repair call feeding back the exact Pydantic `ValidationError` message.
   - Emit a separate `TechnicalCallReceipt` for the initial attempt (`call_key`) and the repair attempt (`f"{call_key}:repair1"`).
   - If repair also fails, return `(None, receipt)` with `status="SCHEMA_REJECTED"` (never silently swallow).
4. **Environment-Driven `GatewayRouteSpec.from_env()`**:
   - Read `VWF_LLM_BASE_URL`, `VWF_LLM_MODEL`, `VWF_LLM_API_KEY_ENV` (default `"BOYU_API_KEY"`), `VWF_LLM_TIMEOUT` (default `45.0`).
   - Reject any `base_url` containing `"dashscope"` with `ValueError("POLICY_VIOLATION: ...")`.

---

### WP-3: Local Cohort PDF Ingestion & In-Silico Predictor Adapter

**Files to create / edit**:
- Update `src/vwf_agent/adapters/local_cohorts.py`
- Create `src/vwf_agent/adapters/predictors.py`
- Update `src/vwf_agent/adapters/__init__.py`

**Exact requirements**:
1. **Local Cohort PDF Loader (`local_cohorts.py`)**:
   - Add `extract_pdf_text(pdf_path: Path) -> tuple[str | None, str | None]` that tries `pdftotext` (via `subprocess.run`, timeout 15s) or `pypdf` if installed; if neither is available, returns `(None, "PDF_EXTRACTOR_UNAVAILABLE")` without crashing or fabricating data.
   - Add `load_local_cohort_cases(cohorts_dir: Path) -> tuple[list[CaseFamilyRecord], list[dict[str, str]], list[str]]` that loads `BRNO_AppendixA_2019.pdf` and `HeartOfEurope_TableS1_2022.pdf` when present, parses cases, runs `detect_brno_hoe_overlaps()`, and returns `(cases, overlaps, warnings)`.
   - Add `match_cases_for_allele(allele: NormalizedAllele, cases: list[CaseFamilyRecord]) -> list[CaseFamilyRecord]` matching on `allele_key` or normalized `canonical_hgvs_c` / `canonical_hgvs_p`.
2. **In-Silico Predictor Adapter (`predictors.py`)**:
   - Implement `PredictorSliceAdapter(slice_path: Path)` reading a local GRCh38 TSV/CSV (`chrom, pos, ref, alt, revel, spliceai_max, alphamissense, cadd_phred`).
   - Implement `build_predictor_evidence_items(allele: NormalizedAllele, scores: PredictorScores, *, rule_set_id: RuleSetId) -> list[EvidenceItem]` using **verified ClinGen VWD VCEP v1.0 thresholds**:
     - `PP3_Supporting` (`category="COMPUTATIONAL"`, `predictor_family="MISSENSE_OR_SPLICING"`): `revel >= 0.644` OR `spliceai_max >= 0.5`.
     - `BP4_Supporting` (`category="COMPUTATIONAL"`, `predictor_family="MISSENSE_OR_SPLICING"`): `revel <= 0.290` AND (`spliceai_max is None` or `spliceai_max < 0.1`).
     - If both REVEL and AlphaMissense are present, emit them with the **same `predictor_family="MISSENSE_CONSERVATION"`** so `rules_06a.py` Guard 7 deterministically deduplicates correlated predictors (RC-13).

---

### WP-4: Non-Degeneracy Audit Tests & Live 5-Variant Verification

**Files to create**:
- `tests/test_phase3_e2e_audit.py`

**Required unit & audit tests (all must pass with 0 warnings)**:
1. `test_env_loader_does_not_override_shell_env`
2. `test_llm_verifier_rejects_hallucinated_quote_and_wrong_allele_and_deterministic_codes`
3. `test_llm_schema_repair_retry_records_both_receipts_and_never_uses_dashscope`
4. `test_conflicting_allele_passages_never_reach_llm_extractor` (verify `c.3797C>T` hits from `PMC10165513` are excluded from `c.3797C>A` extraction inputs)
5. `test_predictor_adapter_vcep_thresholds_and_rc13_dedup` (`revel=0.70` -> `PP3_Supporting`; `revel=0.20, spliceai=0.05` -> `BP4_Supporting`; `revel=0.70 + alphamissense=0.90` -> counted once in 06A)
6. `test_e2e_orchestrator_dry_run_reproducible_and_zero_false_upgrades` (runs `run_end_to_end_pilot` on 5 Exon 28 variants in offline dry-run mode, checks all 4 deliverables + `e2e_audit_summary.json` + `receipts.json`)

**Required final verification command before handoff back to Audit**:
```bash
PYTHONPATH=src /opt/homebrew/bin/python3 -m pytest -v
PYTHONPATH=src /opt/homebrew/bin/python3 -m vwf_agent.cli run-e2e \
  --excel data/raw/Clinvar_HGMD_merge_20260312.xlsx \
  --output-dir outputs/pilot_exon28_e2e_dryrun \
  --exon 28 --hgmd-dm-only --limit 5
```
(Do **NOT** run `--execute-llm` on >5 variants before Audit approves the dry-run and 1-variant/5-variant pilot receipts.)

---

## 4. Audit Checklist (For Planning & Audit Review After Codex Completes)

When Codex finishes, Audit will verify:
- [ ] `git diff src/vwf_agent/rules_06a.py src/vwf_agent/rules_06b.py` is **empty** (deterministic rule engines untouched).
- [ ] All existing **23 tests** + all new Phase 3 tests pass (`pytest -v`, 0 warnings).
- [ ] Zero `dashscope` references allowed; zero hardcoded API keys in diff.
- [ ] `outputs/pilot_exon28_e2e_dryrun/e2e_audit_summary.json` shows exact per-variant counts of ClinVar SCVs, unioned PMIDs, gnomAD v4.1 status, full-text matched vs quarantined passages, and LLM receipt statuses (zero silent fallbacks).
- [ ] On `c.3797C>A` (`PMC10165513`), `c.3797C>T` passages appear **only** in quarantined conflict logs and **zero** times in LLM extraction payloads.
- [ ] After Audit signs off on the 5-variant `--online --execute-llm` pilot receipts (verifying verbatim quotes against cached XML), approve scaling to the 50-variant Exon 28 pilot cohort.
