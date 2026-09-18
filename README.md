# VWF-ETHos

VWF-ETHos is a research repository for von Willebrand disease (VWD) clinical and
mechanistic evidence workflows. The repository contains one current Agent system
plus several supporting and historical computational pipelines. Those pipelines
remain scientifically useful, but they are not all part of the current Agent
runtime.

> Research use only. Computational mechanism consistency is not a clinical
> diagnosis, a functional assay, or ACMG/AMP PS3 evidence.

## Current research system

The current system is the hypothesis-guided VWD clinical/mechanistic Agent,
identified in run manifests as `vwd_hypothesis_guided_agent_v2`.

- Canonical Agent baseline branch:
  `codex/vwd-langgraph-v0-handoff-20260825`
- Repository-normalization branch:
  `chore/vwd-repo-normalization-v1`
- Canonical CLI entrypoint: `scripts/run_vwd_langgraph_v0.py`
- Public graph builder: `src/vwd_clinical_agent/graph.py::build_workflow`
- Active graph implementation:
  `src/vwd_clinical_agent/workflow_v1.py::build_hypothesis_guided_workflow`
- Active tests: `tests/clinical_agent_v0/`
- Mechanism protocol registry: `protocols/vwd_mechanistic_v1/registry.json`

The current semantic chain is:

```text
prepare_input
  -> propose_mechanism_hypotheses
  -> acquire_evidence
  -> reassess_mechanism_hypotheses
  -> plan_mechanism_compute
  -> [skip | exact replay | checkpointed async]
  -> verified mechanism result ingest (when a result exists)
  -> update_mechanism_hypotheses
  -> integrate_reasoning_and_report
```

The graph makes the scientific `compute | skip` decision before choosing an
operational `skip | replay | async` route. Do not treat route availability or a
replay-bank hit as scientific evidence.

### Current status

The graph, open-set hypothesis contracts, hypothesis-directed acquisition,
scientific value-of-information gate, execution routes, checkpoint recovery,
run archive, and offline policy evaluator are implemented and covered by local
contract tests. This is engineering readiness, not clinical validation.

Real GPU protocol wrappers, frozen calibration sets, blinded expert gold,
pre-registered acceptance thresholds, and external clinical validation remain
outstanding. Known limitations are recorded in
[`docs/CURRENT_SYSTEM_MAP.md`](docs/CURRENT_SYSTEM_MAP.md) and the current
workflow/evaluation specification.

### Run and test

Install the Python dependencies from `requirements.txt`, then run from the
repository root. A deterministic minimal run does not require a live LLM:

```bash
PYTHONPATH=. python scripts/run_vwd_langgraph_v0.py \
  --profile minimal \
  --llm-provider deterministic \
  --workbook data/clinical_agent_pilot/vwd_agentic_workflow_deidentified_v3.xlsx \
  --case-id CASE_017 \
  --output-dir output/vwd_hypothesis_eval/skip \
  --mechanism-execution-mode skip \
  --require-valid-mechanism-plans
```

Run the current local regression suite with:

```bash
PYTHONPATH=. python -m pytest -q tests/clinical_agent_v0
```

Live biomedical services, Azure OpenAI, AlphaGenome, Boltz, FoldX, or GROMACS
need additional credentials, data, executables, and/or compute infrastructure.
They are not required by the deterministic contract suite.

## Documentation authority

Use the following order when sources disagree:

1. a user-approved algorithm contract (not yet created);
2. executable invariants and tests;
3. implementation;
4. current system documentation;
5. historical reports, handoffs, comments, and generated readouts.

Current navigation and architecture documents are:

- [`AGENTS.md`](AGENTS.md) — repository and change-governance rules;
- [`docs/CURRENT_SYSTEM_MAP.md`](docs/CURRENT_SYSTEM_MAP.md) — current factual
  architecture and boundaries;
- [`docs/VWD_HYPOTHESIS_GUIDED_AGENT_WORKFLOW_AND_EVALUATION_20260916.md`](docs/VWD_HYPOTHESIS_GUIDED_AGENT_WORKFLOW_AND_EVALUATION_20260916.md)
  — node, state, execution, archive, and evaluation contracts;
- [`docs/MECHANISM_GUIDED_ASYNC_GIT_WORKFLOW_20260910.md`](docs/MECHANISM_GUIDED_ASYNC_GIT_WORKFLOW_20260910.md)
  — offline compute handoff and verified result ingestion;
- [`protocols/vwd_mechanistic_v1/registry.json`](protocols/vwd_mechanistic_v1/registry.json)
  — executable mechanism protocol registry.

The dated documents under `docs/`, output readouts, and handoff notes are
valuable provenance. They are not automatically current architecture authority.
See [`docs/REPOSITORY_AUDIT_20260918.md`](docs/REPOSITORY_AUDIT_20260918.md)
for the repository and test map.

## Supporting and historical computational pipelines

These assets remain in place for reproducibility and evidence production. They
must not be confused with the current Agent graph.

| Area | Main locations | Relationship to current Agent |
|---|---|---|
| AlphaGenome | `scripts/pipeline/`, `data/`, `results/` | Produces transcriptomic and splicing evidence consumed through adapters or evidence packages. |
| AF3 and structural scoring | `Proteo-Structure-Pipeline/`, `structures/` | Supporting structural evidence and historical pipeline. |
| Boltz/FoldX | `scripts/pipeline/`, `output/` | Supporting structure and interaction evidence; external runtime required. |
| GROMACS/MD/SMD | `scripts/pipeline/`, `force_fields/`, `md_data/` | Mechanistic compute assets and reproducibility data; not the LangGraph runtime itself. |
| Old Type-2 classifier | `scripts/agentic_vwf_classifier.py` and related evaluation scripts | Legacy/supporting classifier used by some evidence adapters; not the canonical Agent entrypoint. |
| Legacy clinical graph | `src/vwd_clinical_agent/graph.py::build_legacy_workflow` | Retained for archive reproducibility only. |

No supporting pipeline, research dataset, or historical branch was deleted by
the repository-normalization work.

## Repository layout

```text
src/vwd_clinical_agent/       current Agent implementation and tool adapters
scripts/run_vwd_langgraph_v0.py
                              canonical Agent CLI runner
scripts/mechanism_*.py        mechanism task/result and Git handoff CLIs
scripts/evaluate_mechanism_policy.py
                              offline workflow-policy evaluator
tests/clinical_agent_v0/      active deterministic/contract/integration tests
protocols/vwd_mechanistic_v1/ versioned mechanism protocol registry
mechanism_tasks/              append-only offline compute exchange surface
scripts/pipeline/             supporting AlphaGenome/AF3/Boltz/FoldX/MD pipelines
Proteo-Structure-Pipeline/    historical/supporting structural pipeline
data/                         reviewed inputs and fixtures; handle as sensitive
output/, outputs/, results/   mixed provenance and generated artifacts
docs/                         current specs plus dated historical reports
archived/                     explicitly archived reproducibility assets
```

`output/`, `outputs/`, and `results/` are mixed-purpose historical directories.
Do not delete or bulk-move them without a separate artifact migration plan.

## Before changing the Agent

Classify the proposed change as `DOC-ONLY`,
`REFACTOR-NO-SEMANTIC-CHANGE`, `ALGORITHM / WORKFLOW SEMANTIC CHANGE`,
`EVALUATION CHANGE`, or `RUNTIME / INFRA CHANGE`.

Algorithm or workflow semantic changes must not be implemented until a
user-approved algorithm contract, plan, invariants/tests, adversarial audit,
and semantic diff exist. The next project phase is to write that contract; this
normalization does not invent it.
