# CLAUDE.md

Repository guidance is maintained in [`AGENTS.md`](AGENTS.md). Read it first.
Do not treat the former AlphaGenome/classifier/GPU notes in this file's history
as the current Agent architecture.

For the current hypothesis-guided VWD Agent, use:

- [`docs/CURRENT_SYSTEM_MAP.md`](docs/CURRENT_SYSTEM_MAP.md) for factual
  architecture, boundaries, dependencies, and unresolved questions;
- [`docs/VWD_HYPOTHESIS_GUIDED_AGENT_WORKFLOW_AND_EVALUATION_20260916.md`](docs/VWD_HYPOTHESIS_GUIDED_AGENT_WORKFLOW_AND_EVALUATION_20260916.md)
  for the implemented node/state/evaluation contract;
- [`docs/MECHANISM_GUIDED_ASYNC_GIT_WORKFLOW_20260910.md`](docs/MECHANISM_GUIDED_ASYNC_GIT_WORKFLOW_20260910.md)
  and [`mechanism_tasks/AGENTS.md`](mechanism_tasks/AGENTS.md) for offline GPU
  task handoff rules;
- [`docs/REPOSITORY_AUDIT_20260918.md`](docs/REPOSITORY_AUDIT_20260918.md) for
  the repository, artifact, and test map.

Historical AlphaGenome, AF3, Boltz, FoldX, GROMACS/MD/SMD, and classifier
knowledge remains in the dated documents and pipeline-specific README/runbooks.
It is supporting/reproducibility context, not the default coding-agent brief.
Start with `docs/A40_RUNBOOK.md`, `docs/7A6O_MD_RUNBOOK_2026-06-11.md`,
`docs/AUTOINHIB_MD_VALIDATION_GATES.md`, the dated Boltz result documents, and
`Proteo-Structure-Pipeline/README.md` when that operational history is relevant.

No `PROJECT_CONTRACT.md` exists yet. Do not infer or create scientific policy
from historical notes; record unresolved issues as follow-up contract items.
