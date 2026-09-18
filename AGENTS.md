# AGENTS.md

This file is the root repository/navigation authority for coding agents. It is
not a scientific algorithm contract.

## Canonical development context

- Canonical Agent baseline branch:
  `codex/vwd-langgraph-v0-handoff-20260825`
- Repository-normalization branch:
  `chore/vwd-repo-normalization-v1`
- Canonical CLI: `scripts/run_vwd_langgraph_v0.py`
- Public graph builder: `src/vwd_clinical_agent/graph.py::build_workflow`
- Active graph:
  `src/vwd_clinical_agent/workflow_v1.py::build_hypothesis_guided_workflow`
- State and public contracts: `src/vwd_clinical_agent/schemas.py`
- Active tests: `tests/clinical_agent_v0/`
- Active mechanism registry: `protocols/vwd_mechanistic_v1/registry.json`
- Offline compute exchange: `mechanism_tasks/`

Read `docs/CURRENT_SYSTEM_MAP.md` before changing the Agent. The detailed
implemented workflow contract is documented in
`docs/VWD_HYPOTHESIS_GUIDED_AGENT_WORKFLOW_AND_EVALUATION_20260916.md`.

## Current semantic chain

```text
prepare_input
  -> propose_mechanism_hypotheses
  -> acquire_evidence
  -> reassess_mechanism_hypotheses
  -> plan_mechanism_compute
  -> [skip | replay | async]
  -> verified result ingest when applicable
  -> update_mechanism_hypotheses
  -> integrate_reasoning_and_report
```

Do not change this topology or its node semantics during repository cleanup.
`build_legacy_workflow` is retained only for archive reproducibility.

## Change classification

Before editing, classify the work as exactly one of:

- `DOC-ONLY`
- `REFACTOR-NO-SEMANTIC-CHANGE`
- `ALGORITHM / WORKFLOW SEMANTIC CHANGE`
- `EVALUATION CHANGE`
- `RUNTIME / INFRA CHANGE`

An `ALGORITHM / WORKFLOW SEMANTIC CHANGE` must not be implemented directly.
Stop and obtain a user-approved algorithm contract first. This includes graph
edges, node meaning, probability updates, VOI policy or thresholds, protocol
semantics, clinical reasoning, FHIR semantics, and evaluation denominators.

## Scientific authority

When sources conflict, apply this order:

```text
user-approved contract
> executable invariants/tests
> implementation
> documentation/comments
```

No root `PROJECT_CONTRACT.md` exists yet. Do not invent scientific rules to fill
that gap. Record unresolved semantic questions as `FOLLOW-UP CONTRACT ITEM`.

## Development pipeline

1. Algorithm Contract
2. Implementation Plan
3. Algorithm Invariants + Tests
4. Implementation
5. Adversarial Audit
6. Semantic Diff
7. Merge / Experimental Run

Keep this process skeleton short until the user participates in the contract.

## Repository boundaries

Current Agent code is primarily under `src/vwd_clinical_agent/`, the canonical
runner, the mechanism CLIs, `tests/clinical_agent_v0/`,
`protocols/vwd_mechanistic_v1/`, and `mechanism_tasks/`.

AlphaGenome, AF3, Boltz, FoldX, GROMACS/MD/SMD, the old Type-2 classifier, and
their dated reports are supporting or historical pipelines. They may still feed
evidence into the Agent. Age alone is never a deletion criterion.

`output/`, `outputs/`, `results/`, `data/`, and `md_data/` contain mixed source,
fixture, reproducibility, runtime, and unknown assets. Preserve ambiguous files.
Do not bulk-delete, rename, or untrack them during unrelated work.

## Verification

For documentation-only or no-semantic-change work, run at minimum:

```bash
python -m compileall src scripts
PYTHONPATH=. python -m pytest -q tests/clinical_agent_v0
git diff --check
git status --short
```

If a dependency or external service is unavailable, report `NOT RUN — missing
dependency` (or the specific external requirement). Never report a skipped or
unavailable check as passing.

Every handoff must state whether scientific semantics, LangGraph topology, node
contracts, evaluation semantics, runtime behavior, documentation authority, or
repository navigation changed.
