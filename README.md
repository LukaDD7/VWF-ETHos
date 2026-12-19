# VWF-Variant-Agent

精简、可扩展的 **VWF/VWD 变异致病性重评（06A）与病例分型（06B）Agent 系统**，面向 ClinVar vs HGMD 注释冲突溯源与 VUS 重评试点。

## 设计原则（继承 PDAC v3.0 工程方法论）

1. **严格 Wire 数据契约（`src/vwf_agent/schemas.py`）**：全部对象继承 `Wire(extra="forbid")`，显式区分 `OBSERVED / BELOW_LOD / ZERO / NOT_DETECTED / NOT_TESTED / NOT_REPORTED / MISSING`，显式区分 `REASSESSMENT_PENDING` 与 `RETAINED_VUS`，严格隔离 Agent 候选结论与专家签核。
2. **硬性的确定性 / 语义边界**：
   - **纯 Python 确定性核心**：等位标准化与 VWFP1 同源区标记（`normalize.py`）、06A ClinGen VWF VCEP / ACMG 规则与 Tavtigian 辅助积分（`rules_06a.py`）、06B 2021 VWD 诊断指南决策树（`rules_06b.py`）、跨表病例去重（`llm_extractor.py::deduplicate_cases`）、SQLite 断点续跑状态机（`state_machine.py` + `store.py`）。
   - **隔离式 LLM 抽取层（`llm_extractor.py`）**：默认 `DRY_RUN / deterministic`（0 API 调用）；开启实时调用需显式传入 `execute=True` 与 `GatewayRouteSpec`（环境变量密钥、SHA-256 `TechnicalCallReceipt`、严格 Pydantic 校验、禁止 DashScope），且 **LLM 永不参与 ACMG 计分或指南数值阈值判断**。
3. **四类标准交付物（`reporter.py`）**：自动导出 `variant_evidence_cards.{json,csv}`、`case_family_evidence_table.{json,csv}`、`review_conflict_log.json`、`pilot_summary_report.{json,md}` 以及 `manifest.json` / `receipts.json`。

## 快速运行与验收

```bash
# 运行全部 4 个公开用例 (UC-09..12) + 5 个规则验收用例 (RC-13..17) + 状态机回归测试
PYTHONPATH=src /opt/homebrew/bin/python3 -m pytest -v

# 巡检 Clinvar_HGMD_merge 合并表统计
PYTHONPATH=src /opt/homebrew/bin/python3 -m vwf_agent.cli inspect-merge \
  --excel data/raw/Clinvar_HGMD_merge_20260312.xlsx

# 在外显子 28 VUS（且 HGMD 为 DM/DM?）上跑一轮确定性基线试点
PYTHONPATH=src /opt/homebrew/bin/python3 -m vwf_agent.cli run-pilot \
  --excel data/raw/Clinvar_HGMD_merge_20260312.xlsx \
  --output-dir outputs/pilot_exon28_dm \
  --exon 28 --hgmd-dm-only --limit 50
```

## 渐进扩展路线

- **Phase 1（当前已完成）**：确定性 06A/06B 引擎 + 严格 Schema + SQLite 状态机 + 4 公开用例 & 5 规则用例全套自动化验收 + Merge Excel 读取与基线试点导出。
- **Phase 2（下一步）**：接入 3 个核心线上源（ClinVar VCV XML、gnomAD v4 chr12 本地切片、PubMed/Europe PMC 按 `Publication` 列 PMID 拉取）+ 开启隔离 LLM 抽取器解析 BRNO / Heart of Europe 补表。
- **Phase 3**：按需补接 REVEL / AlphaMissense / SpliceAI 预计算表、EAHAD/LOVD 与双人专家复核签核回写。
