# Type 2B AIM-A1 AlphaFold Server 请求包

## AlphaFold Server 批量导入

每种序列在 A、B 两个体系各用 `202601`、`202602`、`202603`、`202604`、`202605` 五个种子。每个种子对应一条独立的网页请求，`modelSeeds` 只填该请求的一个种子。按每个请求保留五个模型计算，80 条请求共得到 400 个候选结构。 [服务器 JSON 格式](https://github.com/google-deepmind/alphafold/tree/main/server)

已归档的 `WT_A` 和 `WT_B` 各计入种子 `202601` 的一次运行。剩余 78 条按每份至多 30 条分装。种子 `202601` 的名字沿用 `R1306W_A` 等原名，后续种子显式写入请求名，例如 `R1306W_A_seed202602`。 [WT 原始归档](../prediction/af3/README.md) · [80 条请求对照表](../reference/prepared_v1/af3/alphafoldserver/requests.tsv)

| 上传顺序 | 请求数 | 导入文件 |
| --- | ---: | --- |
| 1 | 30 | [type2b_pending_01.json](../reference/prepared_v1/af3/alphafoldserver/type2b_pending_01.json) |
| 2 | 30 | [type2b_pending_02.json](../reference/prepared_v1/af3/alphafoldserver/type2b_pending_02.json) |
| 3 | 18 | [type2b_pending_03.json](../reference/prepared_v1/af3/alphafoldserver/type2b_pending_03.json) |

按平台显示的剩余配额依次导入文件并提交。下载后保留原始结果 ZIP 和网页请求名，归档至 `prediction/af3/{A,B}/<variant>/`。 [AlphaFold Server](https://alphafoldserver.com/)

## 本地 AlphaFold 3 请求文件

已按 `protocols/type2b_aim_md_20261214/study.json` 和四份公开参考文件生成 16 份 AlphaFold 3 输入。请求 JSON 位于 `reference/prepared_v1/af3/`，按 A、B 两种体系分目录。

- `A` 是 256 aa 的 VWF AIM-A1 单链，前体编号 1238–1493。
- `B` 是 VWF AIM-A1 与 GPIbα 复合物。链 A 是 256 aa 的 VWF 构建体，链 B 是 288 aa 的 GPIbα 参考构建体。
- 两种体系都包含 WT、R1306W、R1308C、S1310F、V1316M、R1341W、V1314A 和 A1461D。
- 每份 JSON 使用 `modelSeeds: [202601]`，名称包含变异和体系。

本地 AF3 可从以下单种子模板加载。服务端结果的结构、置信度数据、排名和运行编号应与对应请求名关联保存。

| 体系 | JSON 文件目录 |
| --- | --- |
| A 游离 AIM-A1 | `reference/prepared_v1/af3/A/` |
| B AIM-A1–GPIbα 复合物 | `reference/prepared_v1/af3/B/` |

每个目录内有上述 8 个变异名 JSON，例如 `A/WT.json`、`A/V1314A.json`、`B/WT.json` 和 `B/A1461D.json`。不要把 AF3 预测结果写回请求文件目录。建议保存至 `prediction/af3/{A,B}/<variant>/`，同时记录平台提交日期、运行编号及下载文件 SHA-256。

## 参考输入和复现

生成脚本为 `scripts/pipeline/prepare_type2b_aim_inputs.py`。源文件 URL、SHA-256、UniProt 构建长度、1SQ0 接触对计数和 Biopython 版本记录在 `reference/prepared_v1/manifest.json`。脚本已用 Python 3.12.3 和 Biopython 1.85 运行，得到 8 条 256 aa VWF 序列、288 aa GPIbα 构建体和 73 对距离不超过 0.5 nm 的 1SQ0 链间残基接触。

重新生成本地单种子模板时执行。

```bash
python3.11 -m venv /tmp/vwf-type2b-reference
/tmp/vwf-type2b-reference/bin/pip install biopython==1.85
/tmp/vwf-type2b-reference/bin/python scripts/pipeline/prepare_type2b_aim_inputs.py \
  --raw-dir reference/raw \
  --out-dir reference/prepared_v1
```

输出目录必须不存在，脚本会拒绝覆盖已有结果。请求按蛋白序列生成，不包括糖链。AF3 结果只用于结构核查和候选初始构象，不能替代 7A6O、1SQ0 实验模板的结构处理、糖链建模或 WT 预实验。后续建模和模拟按 [服务器执行手册](TYPE2B_AIM_MD_SERVER_RUN_20261214.md) 进行。
