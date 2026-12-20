# VWF-Variant-Agent

精简、可扩展的 **VWF/VWD 变异致病性重评（06A）与病例分型（06B）Agent 系统**，面向 ClinVar vs HGMD 注释冲突溯源与 VUS 重评试点。

## 当前进展

Phase 4.5 / 5.1 的已审核基线为 `f3d33e5`，当时完整套件 **126/126** 通过。核心目标集为 **229 个** ClinVar VUS 与 HGMD DM/DM? 冲突变异。外显子 28 的 **50 个**试点变异已完成文献匹配、抽取与门禁、预测器接入、06A 重评和 06B 分型。Phase 4.5 快照中，50 个候选均为 VUS，采纳 65 条 06A 证据，0 个候选升为 P/LP。

BRNO-VWD 与 Heart of Europe 的补表已接入本地病例回放，可追溯表型、作者分型及疑似跨论文重叠。Phase 5.1 支持双人复核、分歧仲裁与不可变签字回写。Phase 5.2 提供[医生审阅 Excel](docs/deliverables/pilot50_clinician_review_bundle.xlsx)和[一页式摘要](docs/deliverables/pilot50_clinician_review_brief.md)，供复核试点和确认剩余 179 个变异的推进范围。

## 设计原则（继承 PDAC v3.0 工程方法论）

1. **严格 Wire 数据契约（`src/vwf_agent/schemas.py`）**：全部对象继承 `Wire(extra="forbid")`，显式区分 `OBSERVED / BELOW_LOD / ZERO / NOT_DETECTED / NOT_TESTED / NOT_REPORTED / MISSING`，显式区分 `REASSESSMENT_PENDING` 与 `RETAINED_VUS`，严格隔离 Agent 候选结论与专家签核。
2. **硬性的确定性 / 语义边界**：
   - **纯 Python 确定性核心**：等位标准化与 VWFP1 同源区标记（`normalize.py`）、06A ClinGen VWF VCEP / ACMG 规则与 Tavtigian 辅助积分（`rules_06a.py`）、06B 2021 VWD 诊断指南决策树（`rules_06b.py`）、跨表病例去重（`llm_extractor.py::deduplicate_cases`）、SQLite 断点续跑状态机（`state_machine.py` + `store.py`）。
   - **隔离式 LLM 抽取层（`llm_extractor.py`）**：默认 `DRY_RUN / deterministic`（0 API 调用）；开启实时调用需显式传入 `execute=True` 与 `GatewayRouteSpec`（环境变量密钥、SHA-256 `TechnicalCallReceipt`、严格 Pydantic 校验、禁止 DashScope），且 **LLM 永不参与 ACMG 计分或指南数值阈值判断**。
3. **四类标准交付物（`reporter.py`）**：自动导出 `variant_evidence_cards.{json,csv}`、`case_family_evidence_table.{json,csv}`、`review_conflict_log.json`、`pilot_summary_report.{json,md}` 以及 `manifest.json` / `receipts.json`。

## 离线复现

在已有 Python 3.11+、Pydantic 2 和 pytest 的环境运行。重放 PDF 时，建议使用 Poppler 的 `pdftotext` 以保留表格列。Apple Silicon 和 Intel Mac 常用的安装路径如下。若使用已安装的 `pypdf` 回退，检查 `local_cohorts_audit.json` 的 `parsing_warnings`。

```bash
export PATH="/opt/homebrew/bin:/usr/local/bin:$PATH"
command -v pdftotext
PYTHONPATH=src python3 -m pytest -q -W error
```

请从已审核的本地资料恢复以下 Git 之外的输入。审阅包导出与复核回写只读本地数据，均为 `llm_calls=0`、`source_http_calls=0`。

- `data/raw/Clinvar_HGMD_merge_20260312.xlsx`。导出脚本会与 Phase 4.5 manifest 的 SHA-256 核对，再计算核心目标集和剩余批次。
- `outputs/pilot_exon28_e2e_live50_v2_phase45_local_cohorts/` 的审核快照，以及 Phase 4.3 的 `outputs/pilot_exon28_e2e_live50_v2_phase43_coverage/phase43_coverage_summary.json`。病例、变异卡、冲突和文献可用性统计来自这些主 JSON。
- 若需从 Phase 4.4.1 缓存复现 Phase 4.5，另备 `outputs/pilot_exon28_e2e_live50_v2_phase44_1_fixed/` 及 `data/cohorts/` 下的 `BRNO_AppendixA_2019.pdf` 和 `HeartOfEurope_TableS1_2022.pdf`。

使用已审核快照导出以下文件到新目录。Excel 生成需预先安装 Node.js 与 `@oai/artifact-tool`。脚本默认使用本机 Codex 运行时，也可通过 `--node` 和 `--node-modules` 指向已有安装。

```bash
vwf_repro_dir=$(mktemp -d "${TMPDIR:-/tmp}/vwf-phase52.XXXXXX")
PYTHONPATH=src python3 -m vwf_agent.cli inspect-merge \
  --excel data/raw/Clinvar_HGMD_merge_20260312.xlsx
python3 scripts/phase52_export_clinician_bundle.py export --output-dir "$vwf_repro_dir/bundle"
```

如需先复现 Phase 4.5，在同一临时目录回放本地补表，并在导出命令中加上 `--source-dir "$vwf_repro_dir/phase45"`。

```bash
python3 scripts/phase45_local_cohorts_replay.py --output-dir "$vwf_repro_dir/phase45"
```

## 专家签字与回写

请在审阅包副本的 **专家签字模板** 页按 `target_id` 找到目标，填写最终结论、签字人和 ISO 日期时间。两位意见不一致时需填写仲裁说明。保存副本后，先导出通过 Phase 5.1 schema 校验的决策 JSON，再回写到新目录。变异签字写入变异卡的 `expert_signoff` 和复核日志，病例签字写入复核日志。原始 AI 证据和候选结论可通过 `writeback_audit.json` 的哈希核验。

```bash
python3 scripts/phase52_export_clinician_bundle.py decisions \
  --workbook "$vwf_repro_dir/clinician_filled.xlsx" \
  --output-json "$vwf_repro_dir/decisions.json"
python3 scripts/phase51_review_writeback_demo.py \
  --source-dir outputs/pilot_exon28_e2e_live50_v2_phase45_local_cohorts \
  --decisions-json "$vwf_repro_dir/decisions.json" \
  --output-dir "$vwf_repro_dir/signed"
```

## 推送仓库

本地交付提交就绪后，可配置获准接收交付包的远程。将 `VWF_APPROVED_REMOTE_URL` 设为远程 URL，核对当前状态及远程，再推送 `main`。原始输入、缓存、队列 PDF 与私有配置保存在本地。

```bash
git status --short
git remote -v
git remote add origin "$VWF_APPROVED_REMOTE_URL"
git push -u origin main
```
