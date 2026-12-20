# 2026-12-20 Type 2B MD 进度与 CHARMM-GUI 起点

## 轨迹进度

| 轨迹 | 起点与种子 | 已核验进度 |
| --- | --- | --- |
| WT_A_extended_rep03 | WT A Model 0，CHARMM-GUI 作业 9756165465，202603 | 200 ns 正式 MD 已归档到 19.220 ns，14:11 UTC 核验生产轨迹已达 45.290 ns |
| WT_A_compact_pilot02 | WT A Model 1，沿用已核验的 WT A CHARMM-GUI 参数 | 5.000 ns 短跑完成，501 帧 |
| WT_A_compact_rep01 | Model 1 的 4.80 ns 帧，重新溶剂化，202601 | 双精度最小化及 NVT、四段 NPT 完成，14:11 UTC 核验恢复后正式 MD 已达 21.860 ns |
| WT_A_compact_rep02 | 同一个紧凑态起点，独立初速度种子 202602 | 运行规格已核对，等待并跑位置 |

正式轨迹从 16.3126 ns 的检查点恢复后继续使用原版 TPR。伸展态及紧凑态正式副本各有独立输出目录和 CPU 核。续跑作业位于分布式训练空间的公共科研项目，优先级 NORMAL，平台失败保留 120 分钟，每 30 分钟查询一次。2026-12-20 04:06–04:09 UTC，Model 0 生产与 compact rep01 平衡共用一张卡，利用率 92–100%，显存 1,405 MiB。紧凑态完成 NVT 和四段 NPT 后进入生产。[续跑作业](https://qz.sii.edu.cn/jobs/distributedTrainingDetail/job-53cde2ab-625d-4d87-9370-5b1774f0c59a?spaceId=ws-9dcc0e1f-80a4-4af2-bc2f-0e352e7b17e6) · [原始 CHARMM-GUI 包](../../../reference/charmm_gui/WT_A/model_0_job_9756165465/README.md) · [48 条台账](md48_ledger.tsv) · [能量最小化检查](WT_A_compact_rep01_em_check.json) · [同卡遥测](h200_live_shared_worker.csv)

本目录包含 Model 0 的 18.000–19.000 ns 片段和 Model 1 完整的 0–5.000 ns 预跑。两份 XTC 各含 5,054 个蛋白与糖链原子，每 10 ps 一帧，配套 GRO 是各自片段的首帧。Model 0 的完整生产快照共 1,923 帧，末帧为 19.220 ns。19.2264 ns 检查点、原 TPR、对应的 XTC、EDR、日志和构象证据均已归档到 `agentend2end` 项目盘个人目录下的 `lzy/vwf-type2b-aim-20261214/md_48_20261219/snapshots/20261220_h200_charmm_gui`。计算容器里的 `project-public` 保留紧凑态正式副本输出。Model 0 的续写保存在个人研究目录。[校验值](SHA256SUMS) · [上次快照](../20261219/README.md)

## 13:28 UTC 紧凑态生产检查点恢复

紧凑态正式副本 `WT_A_compact_rep01` 于 13:28:40 UTC 在 GROMACS 写入生产检查点时因文件 I/O 错误退出。步数 10,918,900 对应的新检查点为零字节，已有检查点的时间为 21.2146 ns，配套 XTC、EDR 和日志在其记录偏移处的 MD5 均匹配。故障前 `gmx check` 成功读取 2,184 帧，末帧为 21.830 ns。项目盘完成 10 MiB 写入、fsync 与回读 SHA256 验证。故障输出和两个有效检查点已归档到 `agentend2end` 项目盘个人目录下的 `lzy/vwf-type2b-aim-20261214/md_48_20261219/recovery/20261220T132840Z_WT_A_compact_rep01`。[检查点核验](WT_A_compact_rep01_recovery_check.json)

13:54:59 UTC 原分布式训练作业接收重试请求，使用原 TPR 从 21.2146 ns 续跑，重新积分检查点之后的部分。两条正式 MD 共用一张 H200。计算容器内增加了每 30 分钟读取两条轨迹和检查点的巡检，每 5 秒检查批次中的失败事件。遇到同类检查点 I/O 错误时，脚本先验证检查点及对应输出、备份故障文件并检查磁盘写入，再使用原批次的重试请求恢复。发现积分警告或两次重试的检查点相同时，记录诊断事件。脚本位于研究运行目录下的 `charmm_gui_9756165465/h200_runtime/monitor_active_md.py`。

14:10:06 UTC 紧凑态新写出 21.8308 ns 检查点，14:11 UTC 核对其 XTC、EDR 和日志的 MD5 全部匹配。紧凑态和伸展态分别通过 2,187 帧和 4,530 帧的轨迹检查，最新时间为 21.860 ns 和 45.290 ns。恢复后的 32 次 GPU 采样平均利用率为 91.8%（79–99%），显存占用 1,387 MiB。巡检和自动处理同类故障的脚本已在当前计算容器运行，并用本次故障存档验证了恢复请求和重复检查点的判断。[续跑检查点核验](WT_A_resume_checkpoint_verify_20261220T1411Z.json) · [恢复后 GPU 遥测](h200_after_compact_resume_20261220.csv)

## 单张 H200 的 GROMACS 2024.6 短测

| 每卡并跑轨迹 | 合计 ns/天 | 单条 ns/天 | 平均 GPU 利用率 | 峰值显存 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 69.39 | 69.39 | 58.7% | 695 MiB |
| 2 | 117.67 | 58.83 | 91.0% | 1,387 MiB |
| 3 | 118.38 | 39.46 | 95.1% | 2,078 MiB |

短测使用 WT A 生产 TPR。两条并跑各用 8 个独立 CPU 核，合计吞吐比单条提高约 70%。三条试验按 8、6、6 核分配，比两条多约 0.6% 吞吐。8 卡批次按每卡两条和 128 个独立 CPU 核配置，16 个运行位置经过本地分配检查，仍需整节点实测。12 月 20 日 03:44 UTC 查询时，分布式训练空间内九个 H200 计算组的空闲卡数均为零。[一条与两条实测](h200_md_1_and_2_processes.jsonl) · [三条实测](h200_md_3_processes.jsonl)

## 余下的 CHARMM-GUI 构建

| A 组起点 | 来源 | Q1238–N1493 末端 Cα 距离 | 相邻五帧距离 |
| --- | --- | ---: | ---: |
| 紧凑 | WT A Model 1，4.80 ns | 2.13 nm | 1.73–2.48 nm |
| 伸展 | WT A Model 0，9.15 ns | 5.57 nm | 5.28–6.25 nm |

从两个 WT 短轨迹筛选起始构象，检查 A1 核心几何、天然二硫键、糖键手性和周期镜像距离。在各自 WT 骨架完成七个变异的 FoldX 建模，每个变异和构象核查五个候选，选出 14 份变异蛋白 PDB。ZIP 含 WT 与变异的 16 份蛋白 PDB、八个 O-糖位点、来源和校验值。独立变异 AF3 可同步补充结构核查。[A 组输入 ZIP](Type2B_A_CHARMM_GUI_starts_20261220.zip) · [AlphaFold Server 输出条款](terms_of_use.md)

给 PDB 按包内位点表添加八条双唾液酸化 core 1 O-糖链，保留 C1272–C1458 二硫键并加 ACE、CT3 端基。在 Solution Builder 使用 CHARMM36m、CHARMM TIP3P、0.15 M KCl 并中和，导出原始 GROMACS 作业包，保存 CHARMM-GUI job ID。审核糖链、端基、坐标和拓扑后即可分别提交。已有两类起点对应余下 21 条变异 A 组 MD。重复编号与种子采用紧凑态 202601、202602 和伸展态 202603。[网页操作](../../../reference/charmm_gui/WT_A/README.md) · [研究执行手册](../../../docs/TYPE2B_AIM_MD_SERVER_RUN_20261214.md#3-从游离体系构建糖链和复合物)

每份审核后的回包填到清单的 `systems[variant][A|B].conformers[compact|extended]` 下，提供 `directory`、`coordinates`、`topology`、`index` 和可选 `mdp_directory`。目录相对于清单，文件相对于各自的回包目录。分批生成时用 `--allow-partial`，清单只列本批已审核并准备运行的回包。

```bash
python scripts/pipeline/make_type2b_aim_md_run_specs.py \
  --systems-manifest type2b_reviewed_exports.json --out-dir type2b_md_batch --allow-partial
```

B 组 24 条需使用含糖的 AIM-A1–GPIbα 复合物。从 Model 0 的 10.05 ns 和 Model 1 的 1.65 ns 筛出两个 WT 草模。两者相对 1SQ0 受体的 AIM Cα RMSD 为 2.79 nm，均保留 56 个参考界面接触，距受体小于 2 Å 的 AIM 或糖链重原子均为零，A1 重原子分别为 5 和 8。后续需在局部松弛后复核两种取向、处理 GPIbα 低置信度尾段和修饰，再做 WT B 糖化及预跑。[B 组草模检查](wt_b_drafts.json)

AIM-SMD 按现有手册从通过平衡检查的两类构象建固定长盒 OpenMM 体系，随后验证跨周期边界坐标和 CHARMM 力切换。两条并跑的测量来自 GROMACS 常规 MD。[SMD 操作](../../../docs/TYPE2B_AIM_MD_SERVER_RUN_20261214.md#6-openmm-aim-牵引)
