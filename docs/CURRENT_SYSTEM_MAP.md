# Current System Map

Audit date: 2026-09-18

Scope: factual description of the existing repository; no new scientific rules

## Canonical context

- Canonical Agent baseline branch:
  `codex/vwd-langgraph-v0-handoff-20260825`
- Normalization branch: `chore/vwd-repo-normalization-v1`
- Baseline commit audited: `34cff25ed8b60196aa35f7288695a368747e8488`
- Canonical CLI: `scripts/run_vwd_langgraph_v0.py`
- Public builder: `src/vwd_clinical_agent/graph.py::build_workflow`
- Active implementation:
  `src/vwd_clinical_agent/workflow_v1.py::build_hypothesis_guided_workflow`
- Runtime identifier: `vwd_hypothesis_guided_agent_v2`

`src/vwd_clinical_agent/graph.py::build_legacy_workflow` remains available for
archive reproducibility. It is not the default builder. The compatibility name
`build_three_stage_workflow` delegates to the active hypothesis-guided graph.

## Implemented semantic chain

```text
START
  -> prepare_input
  -> propose_mechanism_hypotheses
  -> acquire_evidence
  -> reassess_mechanism_hypotheses
  -> plan_mechanism_compute
       -> skip_mechanism_compute
       -> replay_mechanism_result
       -> run_mechanism_async -> capture_async_mechanism_result
  -> update_mechanism_hypotheses
  -> integrate_reasoning_and_report
  -> END
```

The code matches the documented high-level chain. No `DOC-CODE CONFLICT` was
found during this audit. The wording “verified mechanism result ingest” applies
to replay/async results that pass the registry, request, result, QC, artifact,
and FHIR checks. The skip/deferred path does not fabricate a result.

## Key source files

| File or directory | Current responsibility |
|---|---|
| `scripts/run_vwd_langgraph_v0.py` | CLI, provider/profile selection, checkpoint/resume, run archive, metrics, and manifest. |
| `src/vwd_clinical_agent/graph.py` | Public current builder and separately named legacy graph. |
| `src/vwd_clinical_agent/workflow_v1.py` | Active nodes, route selection, hypothesis revisions, and final integration. |
| `src/vwd_clinical_agent/schemas.py` | Workflow state plus hypothesis, decision, reasoning, and report schemas. |
| `src/vwd_clinical_agent/acquisition.py` | Agent-visible evidence acquisition policy and execution. |
| `src/vwd_clinical_agent/mechanism_planning.py` | Registry-aware hypothesis validation, VOI decision, proposals, replay signatures, and result bank. |
| `src/vwd_clinical_agent/mechanistic_tasks.py` | Immutable request/result, QC, artifact, digest, and FHIR contracts. |
| `src/vwd_clinical_agent/mechanistic_workflow.py` | Checkpointed async submit/wait/verified-ingest subgraph. |
| `src/vwd_clinical_agent/mechanistic_git.py` | Git task claim/return/collect transport. |
| `src/vwd_clinical_agent/tools/` | FHIR, literature, variant, guideline, computational-panel, and local/online adapters. |
| `scripts/evaluate_mechanism_policy.py` | Offline policy evaluator; does not rerun the graph or compute. |
| `scripts/mechanism_task.py`, `scripts/mechanism_git.py`, `scripts/run_mechanism_workflow.py` | Mechanism task/result and async handoff CLIs. |

## Active tests and protocols

- Active regression root: `tests/clinical_agent_v0/`
- Core graph/replay/async contract:
  `tests/clinical_agent_v0/test_hypothesis_guided_workflow.py`
- Mechanism task/result/Git contract:
  `tests/clinical_agent_v0/test_mechanistic_tasks.py`
- Policy evaluator contract:
  `tests/clinical_agent_v0/test_evaluate_mechanism_policy.py`
- Runner/checkpoint and current compatibility coverage:
  `test_vwd_langgraph_v0.py`, `test_runner_cli_validation.py`, and
  `test_three_stage_workflow.py`
- Active protocol registry: `protocols/vwd_mechanistic_v1/registry.json`
- FHIR protocol resources: `protocols/vwd_mechanistic_v1/fhir/`
- Append-only exchange contract: `mechanism_tasks/README.md` and
  `mechanism_tasks/AGENTS.md`

The complete test classification is in `REPOSITORY_AUDIT_20260918.md`.

## External and runtime dependencies

The deterministic suite uses Python, the packages in `requirements.txt`, Git
for temporary transport tests, and reviewed local workbooks/evidence fixtures.
The full research system may additionally need:

- Azure OpenAI credentials and network access for the live LLM provider;
- biomedical service/snapshot access for online evidence providers;
- AlphaGenome API credentials and model metadata;
- Boltz, FoldX, GROMACS, patched force fields, GPU drivers, and external raw
  artifacts for mechanistic compute;
- an external artifact store for large trajectories and arrays;
- a deployed FHIR validator for release-level parity checks.

These external systems are not silently substituted when unavailable.

## Documentation authority

1. A future user-approved algorithm contract (not present yet).
2. Executable invariants and tests.
3. Implementation.
4. This system map and the current workflow/evaluation and async specifications.
5. Dated reports, handoffs, runbooks, output readouts, comments, and legacy docs.

`README.md` is the repository overview; `AGENTS.md` is navigation and change
governance. Neither defines new scientific behavior.

## Current evaluation status

Implemented and locally testable:

- open-set hypotheses with a retained non-zero `M_UNKNOWN`;
- hypothesis-linked acquisition with challenge/discriminate calls;
- backend-independent scientific compute decision;
- skip, exact replay, and checkpointed async paths;
- fail-closed request/result/QC/artifact/FHIR validation;
- post-compute directional-update invariants;
- run archives and an offline policy evaluator.

Not yet established:

- clinical accuracy or clinical utility;
- validated GPU protocol wrappers for every registered protocol;
- frozen experimental calibration sets and thresholds;
- frozen blinded expert gold and leakage-controlled evaluation splits;
- pre-registered Level I/II/III acceptance thresholds;
- external FHIR validator parity in the deployment environment.

Therefore the accurate claim is engineering/workflow readiness for auditable
evaluation, not validated VWD diagnosis.

## Supporting and legacy boundaries

- AlphaGenome, AF3, Boltz, FoldX, and GROMACS/MD/SMD pipelines produce or
  preserve evidence; they are not LangGraph nodes by directory membership.
- `scripts/agentic_vwf_classifier.py` is an old/supporting classifier and may be
  called by evidence tooling. It is not the canonical Agent.
- `Proteo-Structure-Pipeline/`, `md_data/`, `force_fields/`, `structures/`,
  and most dated compute runbooks are reproducibility/support assets.
- `output/`, `outputs/`, and `results/` have mixed provenance. Their location
  alone does not establish that a file is disposable.
- Dated documents may accurately describe their experiment while being stale
  as a description of the current Agent architecture.

## Known unresolved questions

These are facts or open decisions, not changes made by normalization:

- Computational evidence loaded by the local provider is not yet uniformly
  bridged into all agent-visible hypothesis/reassessment/VOI stages.
- A1-A2 linker and domain-boundary variants can remain under-specified by hard
  domain intervals.
- Calibration/control selection needs explicit self-exclusion or
  leave-one-variant-out behavior.
- Current EIG is a policy heuristic, not a calibrated expected-utility estimate.
- Pilot MD readouts are mechanistic surrogates and do not replace functional
  experiments.
- The repository still needs a user-approved `PROJECT_CONTRACT.md`; its
  scientific invariants and evaluation denominators must not be inferred from
  historical notes.

Each item above is a `FOLLOW-UP CONTRACT ITEM` for the next phase.
