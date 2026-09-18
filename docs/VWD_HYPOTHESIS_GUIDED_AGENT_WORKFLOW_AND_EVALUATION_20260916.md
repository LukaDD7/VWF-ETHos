# VWD 假设驱动 Agent 工作流与评测规范

日期：2026-09-16

实现版本：`vwd_hypothesis_guided_agent_v2`

状态：主图、开放集机制假设、假设定向检索、科学 VOI gate、`skip/replay/async` 三条执行路径、checkpoint 恢复、运行归档和离线 policy evaluator 已实现。真实 GPU protocol wrapper、实验校准集和 blinded 临床 gold 仍是外部验收前置条件。

用途：研究型决策支持和工作流评测。不得把计算机制一致性写成 VWD 亚型确诊、功能实验或 ACMG/AMP PS3。

## 1. 设计目标与关键边界

本次重构解决的不是“多加一段解释文字”，而是把机制假设变成一个可审计、可证伪、可独立评测的工作流状态：

1. 在证据检索之前提出至少两个竞争性已知机制，并强制保留非零概率的 `M_UNKNOWN`；
2. 用假设指导检索，同时要求至少存在可挑战 leading hypothesis 的反确认搜索；
3. 把“科学上是否值得计算”与“本次通过什么后端执行”完全分开；
4. 只有经过 registry、request、result、QC 和 artifact contract 校验的结果才能进入推理；
5. 对 completed directional result 只允许按显式 `supports/contradicts` 方向更新；failed、inconclusive、replay miss 或 deferred 必须保留原排序和概率；
6. 保留每个 revision 的 schema、registry、evidence snapshot、parent revision 和 provider audit，使假设质量、检索 policy、计算决策和最终报告可以分别评测。

`prepare_input` 是确定性前处理节点，不是 Agent。`propose_mechanism_hypotheses` 是第一个 Agent 节点，位于任何证据获取之前。

## 2. 当前执行图

```text
START
  │
  ▼
prepare_input
  │  脱敏、FHIR 化、派生 VWF activity/antigen ratio
  ▼
propose_mechanism_hypotheses
  │  revision=initial；开放集竞争假设
  ▼
acquire_evidence
  │  baseline coverage + support/challenge/discriminate calls
  ▼
reassess_mechanism_hypotheses
  │  revision=post_acquisition
  ▼
plan_mechanism_compute
  │  只决定科学 action=compute|skip
  ├───────────────┬──────────────────┐
  ▼               ▼                  ▼
skip_mechanism_  replay_mechanism_  run_mechanism_async
compute          result             │
                                      ▼
                           capture_async_mechanism_result
  └───────────────┴──────────────────┘
                  │
                  ▼
update_mechanism_hypotheses
  │  revision=post_compute
  ▼
integrate_reasoning_and_report
  │
  ▼
END
```

主入口是 [`build_workflow`](../src/vwd_clinical_agent/graph.py)，其委托给 [`build_hypothesis_guided_workflow`](../src/vwd_clinical_agent/workflow_v1.py)。旧的 `build_three_stage_workflow` 仅作为兼容入口，实际也构建同一 v2 图。

## 3. 节点契约

### 3.1 `prepare_input`

- 将 workbook case 映射为 case-local state 和 FHIR evidence bundle；
- 计算有定义时的 `vwf_activity_antigen_ratio`；
- 初始化 audit、status 和 evidence state；
- 屏蔽源行/病例标识、reported ACMG/HGMD、benign-control marker、作者解释约束和叙述中的显式亚型标签；
- 不应用亚型规则，`subtype_rules_applied=0`。

### 3.2 `propose_mechanism_hypotheses`

该节点只看到脱敏后的 case、派生指标、versioned mechanism catalog 和空 evidence snapshot。输出 `MechanismHypothesisSet(revision="initial")`。

每个 `MechanismHypothesis` 必须包含：

- 稳定的 `H1...Hn` ID 和 registry 中的 `mechanism_id`；
- case-local variant IDs；
- rank、role 和归一化 probability；
- rationale、causal chain、testable predictions、falsifiers；
- evidence/counterevidence refs、evidence gaps、query concepts；
- controller 从 registry 写入的 `subtype_targets`。

集合级硬约束：

- hypothesis ID 和 rank 唯一，rank 从 1 连续开始且概率非递增；
- 恰好一个 rank-1 `leading`；
- 至少两个已知机制；
- 恰好一个 `M_UNKNOWN`，role 为 `unknown` 且概率大于 0；
- 概率总和允许的数值误差为 0.02；
- 禁止出现回顾性标签/答案键 token；
- registry membership、variant locality 和 evidence refs 由 controller 再校验。

LLM 返回不合约时不会自动重试；工作流记录 validation error 和 safety flag，使用透明的 deterministic hypothesis baseline，并在 evaluator 中计为 fallback。

### 3.3 `acquire_evidence`

获取逻辑保留强制 baseline coverage，并为定向调用增加三项结构化字段：

- `hypothesis_ids`：该调用测试哪些假设；
- `evidence_goal`：`baseline | support | challenge | discriminate`；
- `expected_discriminator`：预期能区分假设的观察。

任何非 baseline 调用都必须同时有 hypothesis links 和 discriminator。policy 还要求搜索不只追求确认：至少应存在 `challenge` 或 `discriminate` 调用。not-found、disabled、error 和证据缺失都不是反证。

### 3.4 `reassess_mechanism_hypotheses`

使用已获取、对 Agent 可见的 case-local FHIR evidence 生成 `revision="post_acquisition"`。保留以下连续性：

- 同一 mechanism 跨 revision 保持同一 hypothesis ID；
- 已使用的 ID 不能被静默分配给另一个 mechanism；
- `registry_digest` 在所有 revision 一致；
- `evidence_snapshot_digest` 必须存在；
- 非 initial revision 必须有 `parent_revision_digest`。

### 3.5 `plan_mechanism_compute`

该节点输出 `MechanismComputeDecision`：

- `action="compute"` 时必须指定 selected hypothesis、至少一个不同的 competitor、eligible active protocol、明确 missing evidence、非 adequate 的 evidence sufficiency 和达到 registry 阈值的 expected information gain；
- `M_UNKNOWN` 不能作为计算目标，但必须保留为显式 competitor；
- acquisition 未完成、证据已 adequate、缺口不可计算、protocol 不适用或 EIG 不足时必须 `skip`；
- `skip` 不得预先锁定 hypothesis 或 protocol。

planner prompt 不包含 execution mode、result-bank 路径/命中情况、async worker 可用性或回顾性标签。`MechanismComputeDecision.action` 因而是可比较的科学 policy 输出；`mechanism_compute_route` 是之后由 controller 选择的运行条件。

### 3.6 三种执行路径

| 路径 | 科学 action | 运行语义 | 结果状态 | 是否允许定向更新 |
|---|---|---|---|---|
| `skip` | `skip` | 不应计算 | `not_requested` | 否 |
| `skip` | `compute` | 科学上应计算，但本次执行配置为 defer | `deferred` | 否 |
| `replay` | `compute` | 只查找精确 `compute_signature` | `replayed` / `replay_miss` / `failed` | 仅 completed 且有显式 direction |
| `async` | `compute` | submit → interrupt → collect → resume → ingest | `awaiting_compute` / `ingested` / `failed` | 仅 completed 且有显式 direction |

Replay 的 signature 包含病例、变异、目标/竞争机制、锁定的 acquisition protocol/controls/measurements 和 execution tier/resource budget；排除 task ID、时间、source commit、临床 posterior 文本和 request digest。result-bank 在加载时就验证每条 request/result、registry/protocol digest、QC、measurement 和 signature。不存在精确匹配时 fail closed，不允许跨病例或近似替换。

Async 子图是：

```text
submit_mechanism_task → await_mechanism_result(interrupt) → verified ingest
```

request 写入 append-only store；启用 Git transport 时发布到 `mechanism-task/<task_id>`。恢复前，result 必须先由 `mechanism_git.py collect` 验证并落入本地 store。父图在 `capture_async_mechanism_result` 再次检查 request/result、patient、registry 和 FHIR bundle，不信任子图的未验证状态。

### 3.7 `update_mechanism_hypotheses`

- completed 且 `supports` 非空：被支持机制概率不得下降；
- completed 且 `contradicts` 非空：被反驳机制概率不得上升；
- failed、inconclusive、miss、deferred 或无 directional assessment：不调用 revision provider，`post_compute` 的 ID、mechanism、rank、role 和 probability 必须与 `post_acquisition` 完全一致；
- 只有新生成的 Observation/DocumentReference 能作为新的科学 evidence refs。

### 3.8 `integrate_reasoning_and_report`

最终 reasoning agent 接收假设历史、已验证 evidence、scientific compute decision 和执行状态，并明确知道“hypotheses 是 search priors，不是证据”。最终 `FinalClinicalPackage` 回填 initial/final hypothesis set 和 compute decision，同时保留 abstention、expert review、support/contradiction、limitations 和 provenance。

## 4. 运行方式

以下命令均在仓库根目录执行。生产/真实评测应固定 workbook、registry、代码 commit、provider version、运行参数和 gold version。

### 4.1 默认 defer：评测纯科学 policy

```bash
PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python \
  scripts/run_vwd_langgraph_v0.py \
  --profile minimal \
  --llm-provider deterministic \
  --workbook data/clinical_agent_pilot/vwd_agentic_workflow_deidentified_v3.xlsx \
  --case-id CASE_017 \
  --output-dir output/vwd_hypothesis_eval/skip \
  --mechanism-execution-mode skip \
  --require-valid-mechanism-plans
```

注意：route 为 `skip` 不等于科学 action 必须为 `skip`。若 planner 认为应计算，state 会记录 `action=compute`、`route=skip`、`status=deferred`。这正是无后端条件下评测 VOI policy 所需的分离。

### 4.2 严格 replay

```bash
PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python \
  scripts/run_vwd_langgraph_v0.py \
  --profile minimal \
  --llm-provider deterministic \
  --case-id CASE_017 \
  --output-dir output/vwd_hypothesis_eval/replay \
  --mechanism-execution-mode replay \
  --mechanism-result-bank /path/to/result_bank.jsonl \
  --require-valid-mechanism-plans
```

`replay` 模式必须显式提供 `--mechanism-result-bank`。bank 可以是 JSON、JSONL，或包含 `result_bank.json[l]` 的目录。

### 4.3 本地 append-only async

```bash
PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python \
  scripts/run_vwd_langgraph_v0.py \
  --profile minimal \
  --llm-provider deterministic \
  --case-id CASE_017 \
  --output-dir output/vwd_hypothesis_eval/async \
  --mechanism-execution-mode async \
  --mechanism-task-store /path/to/mechanism_task_store
```

首次运行在 result 不存在时保存 SQLite checkpoint 并停在 mechanism interrupt。外部 worker 产生符合 contract 的 result，并由 store 接受后，用同一 output、case、mode、registry 和 store 恢复：

Runner 会把嵌套子图的 interrupt 展开到病例目录的 `pending_interrupts.json`，并在标准输出中显示 `awaiting_mechanism_compute`、task ID、request digest、task branch（若有）和 expected result 路径；`summary.csv` 与 `metrics.json` 保存 effective status、任务数和 task ID。应以这些字段定位任务，不要从目录顺序猜测 task ID。

从 `pending_interrupts.json` 复制 `<task_id>` 后，可以在同一个 append-only store 中生成模板、校验并接收 worker 结果；模板只是结构起点，必须由受控 protocol runner 填入真实测量、QC、软件版本和 artifact 摘要：

```bash
PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python \
  scripts/mechanism_task.py --store /path/to/mechanism_task_store \
  result-template <task_id> --output /path/to/result.json

# worker 完成 result.json 后，先只读校验；通过后再 append-only ingest
PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python \
  scripts/mechanism_task.py --store /path/to/mechanism_task_store \
  validate-result <task_id> /path/to/result.json

PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python \
  scripts/mechanism_task.py --store /path/to/mechanism_task_store \
  ingest-result <task_id> /path/to/result.json

PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python \
  scripts/mechanism_task.py --store /path/to/mechanism_task_store \
  status <task_id>
```

```bash
PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python \
  scripts/run_vwd_langgraph_v0.py \
  --profile minimal \
  --llm-provider deterministic \
  --case-id CASE_017 \
  --output-dir output/vwd_hypothesis_eval/async \
  --mechanism-execution-mode async \
  --mechanism-task-store /path/to/mechanism_task_store \
  --resume-run-id <run_uuid>
```

不要在 result 尚未通过验证或放入预期 store 后提前 resume；子图会拒绝不存在或不合约的 result。
`ingest-result` 与父图恢复时的二次接收对完全相同内容是幂等的：FHIR Bundle 时间戳取自不可变 result 的 `completed_at`；任何字节语义不同的同 task 内容仍会被 append-only store 拒绝。

### 4.4 Git transport async

Git 模式要求使用仓库内 canonical registry 和默认 `mechanism_tasks` store：

```bash
PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python \
  scripts/run_vwd_langgraph_v0.py \
  --profile minimal \
  --llm-provider deterministic \
  --case-id CASE_017 \
  --output-dir output/vwd_hypothesis_eval/async_git \
  --mechanism-execution-mode async \
  --mechanism-publish-to-git
```

GPU 端 claim/return、本地 collect 和 transport 安全规则见 [`MECHANISM_GUIDED_ASYNC_GIT_WORKFLOW_20260910.md`](MECHANISM_GUIDED_ASYNC_GIT_WORKFLOW_20260910.md)。collect 完成后再用同一 `run_uuid` 和参数恢复主图。

## 5. 运行归档与可追溯性

每个 case 的 canonical v2 artifacts 为：

1. `stage_1_input_preparation.json`
2. `stage_2_initial_mechanism_hypotheses.json`
3. `stage_3_acquisition_agent.json`
4. `stage_4_post_acquisition_hypotheses.json`
5. `stage_5_mechanism_compute_plan.json`
6. `stage_6_mechanism_compute_result.json`
7. `stage_7_post_compute_hypotheses.json`
8. `stage_8_reasoning_agent.json`

此外保存 `final_state.json`、`pending_interrupts.json`、checkpoint history、debug events、provider calls、trace、run manifest、metrics 和 doctor-facing report。旧的 `stage_2_acquisition_agent.json`、`stage_3_reasoning_agent.json` 文件名仍作为下游兼容 alias，不代表当前图仍是三阶段。

异步 interrupt 发生时，父图最后完成的 checkpoint value 仍可能显示 `mechanism_compute_status="proposed"`；runner 会根据嵌套 interrupt 将面向用户的 effective status 归一为 `awaiting_compute`，同时保留原始 `checkpoint_status`，避免把等待中的任务误报成已完成或仅提议。

Manifest 必须能追溯：workflow version、registry 路径/digest、provider name/version、execution mode、result-bank（若有）、checkpoint DB 和 `evaluation_labels_masked=true`。

## 6. 离线评测器

评测器不重跑 workflow、不调用 LLM、不访问 biomedical tools，也不启动 mechanism compute：

```bash
PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python \
  scripts/evaluate_mechanism_policy.py \
  --input output/vwd_hypothesis_eval/skip \
  --input output/vwd_hypothesis_eval/replay \
  --output-dir output/vwd_hypothesis_eval/policy_metrics \
  --gold /path/to/blinded_gold.jsonl \
  --voi-threshold 0.10 \
  --fail-on-invalid-schema
```

`--input` 可重复，接受 run output、`run_archive`、单个 case directory、final-state JSON 或 JSONL。若同时存在 archive final states 和顶层 JSONL，loader 优先 final states，避免重复计数。

输出：

- `mechanism_policy_case_metrics.jsonl`：逐病例完整机器可读指标；
- `mechanism_policy_case_metrics.csv`：审阅表；
- `mechanism_policy_summary.json`：指标以 run-case observation 为统计单位；`case_count`/`unique_case_count` 是去重病例数，`observation_count` 是执行臂观测数；另给出 `by_execution_route` 分层结果和同病例跨 route 的 `paired_route_invariance`（科学 VOI decision 与 task proposal 分别比较）。多执行臂研究应以 route 分层和 paired 指标为主，不把 pooled observation 数误称为独立病例数。

`--fail-on-invalid-schema` 在 initial payload、任一 revision 或 compute decision schema 无效时返回 exit code 2。它不是准确率 gate；没有 blinded expert gold 时，不能声称临床准确率已验证。

一旦提供 `--gold`，默认要求 gold 病例集合与所有被评病例精确一致，并严格检查字段类型、非空 acceptable mechanisms、布尔字段和 protocol/query 列表；缺标注、未使用标注或零匹配都会失败。只有有意进行部分分析时才可加 `--allow-partial-gold`，coverage 缺口会完整写入 summary，零匹配仍失败。模型缺少 VOI decision、selected mechanism、protocol 或 abstention 输出时，在对应 gold 指标中按错误计入分母，不会静默排除。

### 6.1 无 gold 也能计算的结构与过程指标

- hypothesis present、initial schema validity、all-revision schema validity；
- `M_UNKNOWN` retention、competitor count；
- hypothesis ID stability 和 provenance completeness；
- hypothesis/compute planner fallback-free rate；
- hypothesis query coverage；
- acquisition completion、hypothesis-linked call rate、directed-call contract rate；
- challenge/discriminate 是否提供 anti-confirmation search；
- VOI decision presence、threshold concordance、compute-decision schema validity；
- scientific `compute_requested` 与 operational `compute_execution_attempted`；
- compute hit、replay、protocol 和 status；
- post-compute direction validity、non-directional result preservation；
- abstention rate。

### 6.2 blinded gold 指标

Gold 支持 JSON 或 JSONL。最小示例：

```json
{
  "case_id": "OPAQUE_CASE_001",
  "acceptable_mechanisms": ["M6_2B_A1_GOF"],
  "required_query_concepts": ["GPIb", ["loss of function", "functional loss"]],
  "compute_expected": true,
  "acceptable_protocols": ["VWF_A1_2B_GOF_LEGAN2023_V1"],
  "abstention_expected": false
}
```

评测器计算：mechanism recall、任一机制命中、selected mechanism 命中、required query concept coverage、compute decision accuracy、protocol hit 和 abstention accuracy。`M_UNKNOWN` retention 只有在每个可用 revision 中均存在且概率严格大于 0 时才计为通过。

Runner 生成的 `annotation_template.csv` 是专家标注工作底稿；当前 evaluator 读取 JSON/JSONL，因此冻结 gold 时需经审核后转换为上述格式，并独立版本化。不能把模型输出反填为 gold。

## 7. 真实评测的推荐设计

### Level I：mechanism tool validity

目标是验证 protocol readout 是否能重现实验定义的分子表型，而不是验证 Agent。使用冻结的 known positive/negative、matched WT、边界病例和 inconclusive/OOD；报告 sensitivity/specificity、effect direction、replicate consistency、QC failure 和 calibration drift。

### Level II：acquisition and compute policy

在不暴露最终标签、result-bank coverage 和 worker availability的条件下评测：

- 初始 hypothesis recall 与 `M_UNKNOWN` 保留；
- query concept coverage 和反确认搜索；
- 是否选对计算时机、目标机制、竞争机制和 protocol；
- replay miss 不得改变科学 compute decision；
- 计算成本、defer/miss/inconclusive 比例和信息增益。

推荐按 variant/domain/family 做 group holdout，避免同位点或近亲信息跨 split 泄漏。

### Level III：end-to-end clinical decision support

在 Level I/II 固定后评测 subtype ranking、macro-F1、Brier/calibration、abstention utility、专家复核负担、增量价值和安全错误。至少报告三组对照：

1. 无机制计算的 `skip/defer`；
2. 同一 scientific policy 的 exact replay；
3. 同一 policy 的真实 async compute。

三组必须共享病例、脱敏方案、registry、provider、prompt、EIG threshold 和 gold；差异只能来自执行条件。否则不能把提升归因给机制计算。

## 8. 验收门槛

### 8.1 每次运行应检查的 gate

- 全部 selected cases 产生 initial、post-acquisition、post-compute 三个合法 revision；
- 三个 revision 均保留概率大于 0 的 `M_UNKNOWN`；
- hypothesis ID 连续，registry/evidence/parent digest 完整；
- directed acquisition calls 具备 links 和 discriminator，且有 challenge/discriminate；
- scientific decision 不受 backend route 或 replay availability 影响；
- compute action 只产生 registry-eligible TaskProposal；
- replay 只接受 exact validated signature；miss、failed、inconclusive 不改变 direction；
- completed result 的 support/contradiction 更新方向正确；
- async 恢复只消费经过 store/Git collect 和父图二次校验的结果；
- `--require-valid-mechanism-plans` 全部通过；需要正式报告时再同时启用 `--require-valid-final-reports`；
- evaluator 使用 `--fail-on-invalid-schema` 返回 0。

其中 runner 的两个 `--require-*` flag 与 evaluator 的 `--fail-on-invalid-schema` 会直接产生非零 exit code；anti-confirmation、query coverage、provenance completeness、compute hit 和 update direction 等其余指标由 evaluator 输出，需由研究方案或 CI 显式设置阈值，当前 CLI 不会替研究者决定合格线。

### 8.2 宣称“可真实评测”前的外部 gate

- protocol runner 对冻结的实验 calibration set 达到预注册阈值；
- blinded expert gold 在运行前冻结并单独版本化；
- 评测 split 无 variant/domain/family 泄漏；
- result-bank coverage、miss 和 inconclusive 单独报告，不做选择性剔除；
- provider/prompt/registry/code commit/threshold 全部冻结；
- 临床性能提供置信区间，并与无计算 baseline 做配对比较；
- failure、abstention、专家升级和潜在伤害病例逐例审计；
- FHIR export 在部署环境通过内部 parity 检查和官方 validator。

在这些外部 gate 完成前，可以严谨地表述为“工作流和评测基础设施已达到可运行、可审计、可做 blinded evaluation 的质量”，不能表述为“机制模型或临床诊断性能已验证”。

### 8.3 2026-09-18 两病例回放发现的已知限制

- 本地 computational provider 载入的 AlphaGenome、Boltz/MD `EvidenceItem` 尚未全量桥接到 initial hypothesis、reassessment 和 VOI 所使用的 agent-visible evidence；因此可能出现“最终 reasoning 可见，但假设更新不可见”的断层。
- A1–A2 linker 和 domain boundary 变异仍可能被标记为 `unknown`；多变异病例应同时使用表型和边界上下文触发机制假设，不能只依赖硬区间匹配。
- protocol calibration/control set 必须对当前受测变异执行 self-exclusion/leave-one-variant-out；当前 registry 内的个别已知阳性对照可能与受测变异重合。
- 当前 EIG 主要是策略启发式分数，不应解读为经 protocol 性能、成本和失败概率校准的真实 expected information gain。
- pilot equilibrium MD 只能作为方向性 triage；RMSF/SASA/contact 等 surrogate 不能直接替代 HDX、剪切力释放或功能性 GPIb 结合实验。

这些限制不影响 schema、task digest、async resume 和 fail-closed contract 的工程验证结论，但在其修复并经盲法回归前，不应将当前结果用于宣称机制假设或 MD policy 的临床有效性。

## 9. 代码与测试入口

| 范围 | 入口 |
|---|---|
| 主图与状态更新 | [`src/vwd_clinical_agent/workflow_v1.py`](../src/vwd_clinical_agent/workflow_v1.py) |
| 对外 graph builder | [`src/vwd_clinical_agent/graph.py`](../src/vwd_clinical_agent/graph.py) |
| hypothesis/compute schemas | [`src/vwd_clinical_agent/schemas.py`](../src/vwd_clinical_agent/schemas.py) |
| registry-aware planning/replay | [`src/vwd_clinical_agent/mechanism_planning.py`](../src/vwd_clinical_agent/mechanism_planning.py) |
| immutable task/result contracts | [`src/vwd_clinical_agent/mechanistic_tasks.py`](../src/vwd_clinical_agent/mechanistic_tasks.py) |
| checkpointed async subgraph | [`src/vwd_clinical_agent/mechanistic_workflow.py`](../src/vwd_clinical_agent/mechanistic_workflow.py) |
| batch/CLI runner | [`scripts/run_vwd_langgraph_v0.py`](../scripts/run_vwd_langgraph_v0.py) |
| offline evaluator | [`scripts/evaluate_mechanism_policy.py`](../scripts/evaluate_mechanism_policy.py) |
| 主图、replay、async contract tests | [`tests/clinical_agent_v0/test_hypothesis_guided_workflow.py`](../tests/clinical_agent_v0/test_hypothesis_guided_workflow.py) |
| evaluator tests | [`tests/clinical_agent_v0/test_evaluate_mechanism_policy.py`](../tests/clinical_agent_v0/test_evaluate_mechanism_policy.py) |

建议的本地回归入口：

```bash
PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python -m pytest -q \
  tests/clinical_agent_v0/test_hypothesis_guided_workflow.py \
  tests/clinical_agent_v0/test_evaluate_mechanism_policy.py \
  tests/clinical_agent_v0/test_mechanistic_tasks.py \
  tests/clinical_agent_v0/test_three_stage_workflow.py \
  tests/clinical_agent_v0/test_vwd_langgraph_v0.py
```

完整临床 Agent 回归应运行：

```bash
PYTHONPATH=. /opt/anaconda3/envs/tiantan_mac/bin/python -m pytest -q tests/clinical_agent_v0
```
