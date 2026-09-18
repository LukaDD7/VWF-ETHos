# Repository Normalization Audit

Audit date: 2026-09-18

Baseline: `codex/vwd-langgraph-v0-handoff-20260825` at `34cff25`

Purpose: navigation and artifact classification only; no runtime redesign

The audit was performed before normalization edits. The working tree already
contained unrelated modified and untracked research files. They were preserved
and excluded from the normalization commit unless explicitly listed as a
normalization file.

## Top-level inventory

Counts and sizes include tracked, untracked, ignored, and cache files present in
the audited working copy; they are orientation data, not a retention policy.

| Path | Observed scale | Audit interpretation |
|---|---:|---|
| root files | README/guidance, requirements, changelogs, handoffs, one ZIP, generated presentation | Mixed navigation, configuration, legacy handoff, and binary assets. |
| `src/` | 111 files, 2.4 MB | Current package plus local bytecode caches. |
| `scripts/` | 216 files, 3.2 MB | Current CLIs mixed with supporting and historical pipelines. |
| `tests/` | 44 files, 1.5 MB | Current tests plus caches and one ambiguous untracked root test. |
| `docs/` | 81 files, 1.1 MB | Current specifications mixed with dated reports/runbooks. |
| `data/` | 15 files, 924 KB | Reviewed inputs, workbooks, raw tables, and processed matrices. |
| `output/` | 4,740 files, 533 MB | Mixed tracked reproducibility artifacts and local runtime output. |
| `outputs/` | 3,299 files, 5.2 GB | Mixed evidence deliveries, run archives, reports, and local output. |
| `results/` | 13 files, 10 MB | Historical AlphaGenome tables/workbooks; mixed provenance. |
| `archived/` | 5 files, 192 KB | Explicitly archived Phase-4 assets. |
| `Proteo-Structure-Pipeline/` | 85 files, 23 MB | Supporting AF3/structure pipeline and literature assets. |
| `mechanism_tasks/` | 9 files, 36 KB | Current append-only task exchange skeleton. |
| `protocols/` | 5 files, 44 KB | Current mechanism registry and FHIR protocol resources. |

`md_data/`, `force_fields/`, `structures/`, and `figures/` are additional
supporting/reproducibility roots. In particular, `md_data/` contains the largest
tracked files observed during this audit.

## Repository map

### CURRENT AGENT CORE

- `scripts/run_vwd_langgraph_v0.py`
- `src/vwd_clinical_agent/graph.py::build_workflow`
- `src/vwd_clinical_agent/workflow_v1.py`
- `src/vwd_clinical_agent/schemas.py`
- `src/vwd_clinical_agent/acquisition.py`
- `src/vwd_clinical_agent/evidence_analysis.py`
- `src/vwd_clinical_agent/evidence_quality.py`
- `src/vwd_clinical_agent/mechanism_planning.py`
- `src/vwd_clinical_agent/mechanistic_tasks.py`
- `src/vwd_clinical_agent/mechanistic_workflow.py`
- `src/vwd_clinical_agent/mechanistic_git.py`
- `src/vwd_clinical_agent/run_archive.py`
- `src/vwd_clinical_agent/workbook.py`
- `src/vwd_clinical_agent/tools/`
- `scripts/evaluate_mechanism_policy.py`
- `scripts/mechanism_task.py`, `scripts/mechanism_git.py`, and
  `scripts/run_mechanism_workflow.py`

### CURRENT AGENT TESTS

- `tests/clinical_agent_v0/`

Some tests cover adapters and evidence-building pipelines rather than graph
topology directly, but they protect inputs that the current Agent consumes.

### CURRENT AGENT PROTOCOLS

- `protocols/vwd_mechanistic_v1/registry.json`
- `protocols/vwd_mechanistic_v1/fhir/`
- `mechanism_tasks/README.md`
- `mechanism_tasks/AGENTS.md`
- `mechanism_tasks/{requests,claims,results,ingested,artifacts}/`

### ACTIVE SUPPORTING PIPELINES

- `scripts/pipeline/` — AlphaGenome, Boltz/FoldX, MD/SMD, evidence packaging,
  and evaluation helpers still used to produce Agent evidence.
- `scripts/clinical_agent/` — evidence preparation, report/export, replay, and
  audit utilities; status varies by script and should be checked at call sites.
- `Proteo-Structure-Pipeline/` — AF3 and structural feature production.
- `force_fields/`, `structures/`, `opencl_vendors/`, and selected `md_data/` —
  compute inputs and environment support.
- `data/` and reviewed compact bundles under `outputs/` — current local inputs
  and evidence packages where referenced by code/tests.

### LEGACY BUT REPRODUCIBILITY-RELEVANT

- `src/vwd_clinical_agent/graph.py::build_legacy_workflow`
- `scripts/agentic_vwf_classifier.py` and classifier evaluation/readout scripts
- old AlphaGenome four-step pipelines and Type-2 classifier documentation
- dated AF3/Boltz/GROMACS/MD/SMD runbooks and experiment handoffs
- `archived/`
- tracked historical runs under `output/` and `outputs/`
- tracked processed tables, figures, presentations, PDFs, workbooks, and MD
  trajectories that document prior experiments

Legacy does not mean safe to delete. Some current evidence adapters still read
historical products or call supporting classifier code.

### STALE DOCUMENTATION

Before normalization, root `README.md`, root `AGENTS.md`, and `CLAUDE.md`
presented AlphaGenome-DFR/old classifier work as the current architecture. They
have been replaced or redirected to current guidance.

The following classes are non-authoritative for current architecture even when
their experiment-specific content remains valid:

- dated `PHASE*`, classifier, Type-2 analysis, GPU setup, and MD/SMD handoffs;
- `pass_to_CC.md` and other point-in-time handoff notes;
- run-specific readouts under `docs/`, `output/`, and `outputs/`;
- pre-hypothesis-guided “V0” and “three-stage” descriptions, except where a
  current document explicitly describes compatibility aliases.

No dated document was deleted or rewritten merely because it is old.

### GENERATED / RUNTIME ARTIFACTS

- `__pycache__/`, `.pytest_cache/`, `*.pyc`, logs, backups, and temp directories
- LangGraph `run_archive/`, `checkpoints.sqlite`, debug/state/provider JSONL,
  pending interrupt files, and evaluation scratch output
- GROMACS raw trajectories/checkpoints/run files generated below `output/` or
  `outputs/`
- FoldX work directories, PAE caches, plots, local result banks, and temporary
  manifests unless explicitly reviewed as a fixture or reproducibility artifact

New obvious runtime state is covered by `.gitignore`. Existing tracked artifacts
were not removed or untracked.

### AMBIGUOUS — DO NOT DELETE

- mixed `output/`, `outputs/`, and `results/` subtrees
- untracked experiment reviews, presentation assets, result bundles, and local
  server-returned evidence already present at audit time
- `data/raw_tables/`, de-identified workbooks, and processed tables without an
  explicit fixture/source manifest
- compact FHIR bundles and manifests that may be either generated outputs or
  frozen evaluation inputs
- `foldx_a1_gpiba_results.zip`, tracked PDFs/PPTX/XLSX, and other large binaries
  pending an artifact-store and provenance decision

## Artifact classification

| Class | Observed examples | Normalization action |
|---|---|---|
| SOURCE / FIXTURE / GOLD | source code, schemas, policies, protocol registry, reviewed workbooks and test fixtures | Keep. No frozen blinded clinical gold was identified; do not label model outputs as gold. |
| REPRODUCIBILITY ARTIFACT | processed matrices, compact FHIR bundles/manifests, historical summaries, structures, selected experiment outputs | Keep; add provenance in a future artifact migration. |
| GENERATED OUTPUT | run archives, evaluation directories, generated plots/reports, local result banks | Ignore new runtime instances where unambiguous; do not remove tracked history in this change. |
| LARGE BINARY | approximately 63 MB tracked XTC trajectories in `md_data/`, a 16 MB FoldX ZIP, PDFs, PPTX, XLSX, TPR | Keep for now; inventory and migrate separately. |
| LOCAL RUNTIME STATE | SQLite checkpoints, debug/state traces, caches, logs, temp dirs, FoldX work dirs | Add ignore rules; preserve existing files. |
| UNKNOWN | mixed output subtrees and unmanifested local/untracked assets | Preserve and flag for owner review. |

At audit time, Git tracked 2,293 files under `output/`, 770 under `outputs/`, and
13 under `results/`. Thousands of additional local files were present. This is
why directory-wide deletion or ignore rules would be unsafe.

## Test map

All files below are under `tests/clinical_agent_v0/`.

| Test | Protects | Type | Deterministic | External dependency |
|---|---|---|---|---|
| `test_hypothesis_guided_workflow.py` | open-set hypotheses, label blinding, scientific/operational route separation, exact replay, directional update, async interrupt/resume | contract + integration | Yes | Python deps, Git CLI for temporary local repos |
| `test_evaluate_mechanism_policy.py` | evaluator schema, metrics, gold coverage, route stratification, invalid-run failure | contract + unit | Yes | local filesystem only |
| `test_mechanistic_tasks.py` | immutable requests/results, digests, QC, artifacts, FHIR conversion, Git transport, async subgraph | contract + integration | Yes | Git CLI; temporary local repos, no network/GPU |
| `test_vwd_langgraph_v0.py` | workbook parsing, graph smoke, fallback accounting, nested interrupt flattening, resume/source-digest contract | integration | Yes with frozen workbook | local de-identified workbook |
| `test_runner_cli_validation.py` | CLI argument fail-fast behavior | unit | Yes | none beyond imports |
| `test_three_stage_workflow.py` | compatibility entrypoint, acquisition/reasoning evidence contracts, label masking, citations, terminal report behavior | contract + integration | Yes with fixtures | local Type 1/2B workbooks for selected tests |
| `test_fhir_tools.py` | FHIR value fidelity, providers/adapters, evidence conflict and archive behavior | unit + integration | Yes; live calls are mocked/avoided | local fixtures/snapshots and Python deps |
| `test_computational_panel.py` | variant-local AlphaGenome/Boltz/MD evidence packaging, status and QC semantics | integration | Yes with frozen artifacts | repository evidence bundles |
| `test_evidence_semantics.py` | percentage/delta direction, prompt/report semantics, FHIR-source parity, bounded review/retry | unit + contract | Yes | NumPy/Pandas and local fixtures |
| `test_type1_server_bundle.py` | AlphaGenome track planning, signed deltas, variant/case-local packaging | unit + contract | Yes | NumPy/Pandas; no live API |
| `test_alphagenome_config.py` | credential precedence and safe configuration representation | unit | Yes | temporary files/environment only |

`tests/test_vwd_clinical_agent.py` was untracked at audit time and is classified
as ambiguous until its intended role and provenance are reviewed.

## Documentation map

### Current

- `README.md` — repository-level overview
- `AGENTS.md` — navigation and change governance
- `docs/CURRENT_SYSTEM_MAP.md` — factual current architecture
- `docs/VWD_HYPOTHESIS_GUIDED_AGENT_WORKFLOW_AND_EVALUATION_20260916.md`
  — detailed implemented workflow/evaluation specification
- `docs/MECHANISM_GUIDED_ASYNC_GIT_WORKFLOW_20260910.md` — async compute handoff
- `protocols/vwd_mechanistic_v1/registry.json` — executable protocol facts

### Supporting or historical

- all dated computational readouts, GPU/MD/SMD runbooks, classifier documents,
  and old pipeline reports
- `DEV_PROTOCOL_STANDARD.md` — general development/operational process, not the
  current Agent architecture or scientific authority
- `CLAUDE.md` — redirect only; it does not duplicate historical operations

## Follow-up contract and cleanup items

1. Write the user-approved `PROJECT_CONTRACT.md` and freeze scientific
   invariants before any semantic change.
2. Resolve the evidence-visibility gap across initial hypothesis,
   reassessment, VOI, and final reasoning.
3. Define boundary-variant handling without silently changing domain semantics.
4. Specify calibration self-exclusion and leakage-controlled splits.
5. Define what EIG means, its calibration inputs, costs, and acceptance threshold.
6. Define allowed claims for MD/AI surrogates versus functional evidence.
7. Create a provenance manifest for source, fixture, gold, and reproducibility
   assets; no blinded clinical gold is currently declared.
8. Plan an artifact-store/LFS migration for tracked trajectories, archives,
   checkpoints, and other large binaries without rewriting shared history.
9. Decide which historical run archives remain in Git and which should become
   tagged releases or external immutable artifacts.
10. Review ambiguous untracked assets separately from this normalization commit.

## Destructive actions

None. No source, data, documentation, output, branch, or history was deleted,
moved, untracked, reset, or force-pushed by normalization.

## Normalization verification

- `python -m compileall -q src scripts`: passed with the project environment.
- `PYTHONPATH=. python -m pytest -q tests/clinical_agent_v0`: 162 passed.
- Live LLM, biomedical API, AlphaGenome, Boltz, FoldX, and GPU/MD runs were not
  required or invoked for this documentation-only change.
