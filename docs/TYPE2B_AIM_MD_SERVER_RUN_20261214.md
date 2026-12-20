# 2B 型 VWD 的 AIM-A1 分子模拟服务器执行手册

依据《2B型VWD分析方法》§1.1–1.10。先核对参考序列和模板，再完成 WT 游离和结合体系的建模及短程预实验。首批常规 MD 的主分析是 8 种序列 × 2 种体系 × 3 个重复 × 200 ns，共 48 条轨迹和 9.6 μs。无糖对照、延长采样和 SMD 另估算资源。

[研究配置](../protocols/type2b_aim_md_20261214/study.json)列出待预实验确认的参数。[参考输入脚本](../scripts/pipeline/prepare_type2b_aim_inputs.py)生成序列、映射及固定界面表。结构修复、拓扑构建和后续计算从相应步骤的实际产物接续。

2026-12-19，WT A Model 0 的首条正式 MD 和 Model 1 的 5 ns 验证均已进入生产。[轨迹快照、48 条台账和项目盘实测](../results/type2b_aim_md_20261214/20261219/README.md)。

2026-12-20 02:42 UTC 已核实续跑。Model 1 紧凑态验证完成 5.000 ns（501 帧）。原双卡作业在 12 月 19 日 20:22 UTC 被平台按资源利用率规则自动回收，Model 0 末帧为 16.870 ns。停机轨迹和检查点均已归档到 `agentend2end`。Model 0 通过原 TPR 从 16.3126 ns 的检查点续写，新帧已通过 `gmx check`。续跑用公共科研项目的单张 H200，优先级 NORMAL，失败保留 120 分钟，30 分钟巡检已覆盖新作业。[原作业](https://qz.sii.edu.cn/jobs/distributedTrainingDetail/job-b46a1455-c867-4f79-8864-49ee14195f2b?spaceId=ws-9dcc0e1f-80a4-4af2-bc2f-0e352e7b17e6) · [续跑作业](https://qz.sii.edu.cn/jobs/distributedTrainingDetail/job-53cde2ab-625d-4d87-9370-5b1774f0c59a?spaceId=ws-9dcc0e1f-80a4-4af2-bc2f-0e352e7b17e6)

2026-12-20，Model 0 的正式 MD 已归档至 19.220 ns。WT A 短轨迹筛出了紧凑和伸展两类 CHARMM-GUI 起点，七个变异的匹配蛋白 PDB 均已生成。单张 H200 各用 8 个 CPU 核并跑两条 MD，实测总吞吐为 117.67 ns/天。[起点包、H200 实测、轨迹及当前 48 条台账](../results/type2b_aim_md_20261214/20261220/README.md)

七个变异的 A 组构建可交由 CHARMM-GUI 网页操作，每种变异分别提交两个起点。[14 份输入、网页参数和原包回传要求](TYPE2B_CHARMM_GUI_A_HANDOFF_20261220.md)

## 0. 拉取分支和准备目录

在服务器的 `VWF-ETHos` 仓库根目录用 Bash 执行。首次检出后，后续更新用 `git pull --ff-only`。

```bash
git fetch origin
git switch --track origin/codex/type2b-aim-md-20261214
```

```bash
export VWD_TYPE2B_REPO="$PWD"
export VWD_TYPE2B_RUN="$PWD/../vwf-type2b-aim-20261214"
mkdir -p "$VWD_TYPE2B_RUN/reference/raw"
git rev-parse HEAD > "$VWD_TYPE2B_RUN/git_revision.txt"
df -h "$VWD_TYPE2B_RUN"
```

可把 `VWD_TYPE2B_RUN` 指向服务器的项目存储或 scratch。在每个运行目录保存来源、命令、参数、版本、校验值、开始和结束时间、失败原因及重跑记录。临床资料留在有权限的研究数据区。用 WT 小作业记下 `nvidia-smi`、驱动和 CUDA、`gmx --version` 的 GPU 能力、ns/day 和输出体积，再估算批量 GPU 时和存储。

| 用途 | 软件与官方入口 |
| --- | --- |
| 环境 | 参考准备使用 Python 3.11 和 [Biopython 1.85](https://pypi.org/project/biopython/1.85/)。其余工具各用独立环境或容器，可从 [Miniforge](https://github.com/conda-forge/miniforge/releases)起步。 |
| 结构预测 | [ColabFold 安装与使用](https://github.com/sokrypton/ColabFold)、[版本发布](https://github.com/sokrypton/ColabFold/releases)、[AlphaFold Server](https://alphafoldserver.com/)、[AlphaFold 3 本地安装及权重申请](https://github.com/google-deepmind/alphafold3/blob/main/docs/installation.md)。 |
| 结构检查与突变 | [PyMOL](https://pymol.org/)、[FoldX](https://foldxsuite.crg.eu/)、[PDBFixer](https://github.com/openmm/pdbfixer)、[PROPKA](https://github.com/jensengroup/propka)。 |
| 糖链与拓扑 | [CHARMM-GUI Glycan Reader & Modeler](https://www.charmm-gui.org/?doc=input/glycan)、[Solution Builder](https://www.charmm-gui.org/?doc=input/solution)、[Enhanced Sampler 模块说明](https://www.charmm-gui.org/?doc=log)。用官方界面下载原始作业包。 |
| 模拟与轨迹分析 | [GROMACS 2024.6 源码下载](https://manual.gromacs.org/2024.6/download.html)、[CUDA 构建说明](https://manual.gromacs.org/2024.6/install-guide/index.html)、[OpenMM 8 安装](https://docs.openmm.org/8.2.0/userguide/application/01_getting_started.html)、[MDAnalysis 2 安装](https://userguide.mdanalysis.org/stable/installation.html)。 |
| 补充分析 | [HADDOCK 2.4](https://www.bonvinlab.org/software/haddock2.4/)、[gmx_MMPBSA](https://valdes-tresanco-ms.github.io/gmx_MMPBSA/dev/installation/)、[AmberTools](https://ambermd.org/GetAmber.php)。优先用独立环境验证 CHARMM 糖拓扑和 PB 半径。 |

## 1. 下载参考数据并生成预测输入

四个数据文件分别为 [VWF P04275](https://www.uniprot.org/uniprotkb/P04275/entry)、[GP1BA P07359](https://www.uniprot.org/uniprotkb/P07359/entry)、[7A6O](https://www.rcsb.org/structure/7A6O) 和 [1SQ0](https://www.rcsb.org/structure/1SQ0)。也可把下载好的四个同名文件传到服务器的 `reference/raw/`。

```bash
(
  set -e
  cd "$VWD_TYPE2B_RUN/reference/raw"
  fetch_reference() {
    local filename="$1" url="$2"
    if [ -s "$filename" ]; then
      return
    fi
    curl --fail --show-error --location --retry 3 --connect-timeout 15 \
      --max-time 180 --output "$filename.part" "$url"
    mv "$filename.part" "$filename"
  }
  fetch_reference P04275.fasta https://rest.uniprot.org/uniprotkb/P04275.fasta
  fetch_reference P07359.fasta https://rest.uniprot.org/uniprotkb/P07359.fasta
  fetch_reference 7A6O.cif https://files.rcsb.org/download/7A6O.cif
  fetch_reference 1SQ0.cif https://files.rcsb.org/download/1SQ0.cif
  sha256sum P04275.fasta P07359.fasta 7A6O.cif 1SQ0.cif > SHA256SUMS
)
```

```bash
(
  set -e
  cd "$VWD_TYPE2B_REPO"
  python3.11 -m venv "$VWD_TYPE2B_RUN/.venv-reference"
  reference_python="$VWD_TYPE2B_RUN/.venv-reference/bin/python"
  "$reference_python" -m pip install biopython==1.85
  "$reference_python" -m pip freeze > "$VWD_TYPE2B_RUN/reference/python_packages.txt"
  "$reference_python" scripts/pipeline/prepare_type2b_aim_inputs.py \
    --raw-dir "$VWD_TYPE2B_RUN/reference/raw" \
    --out-dir "$VWD_TYPE2B_RUN/reference/prepared_v1"
)
```

运行成功后检查 `manifest.json`、`residue_mapping.tsv` 和 `interface_1sq0.tsv`。当前参考文件生成 8 种 256 aa VWF 序列、288 aa 的受体构建体以及 73 对 ≤0.5 nm 的 1SQ0 链间残基接触。两种预测工具分别获得 A、B 各 8 份输入，位于 `af2/{A,B}/` 和 `af3/{A,B}/`。脚本对意外的模板差异和参考氨基酸不符报错，核查来源后用新输出目录重跑。

| 模板 | 建模前核对的事项 |
| --- | --- |
| 7A6O A 链 | 实验 Cα 坐标覆盖 VWF 前体 1262–1466。保留 A1 核心作为骨架，补齐 1238–1493 的完整 AIM-A1。移除 B 链 VHH81 和结晶添加物，保留 C1272–C1458。模板 1381 位为 A，进入所有模型之前按 P04275 将该侧链建为 T。 |
| 1SQ0 A 链 | 用于复合物的参考结合方向和几何界面。链内 PDB 编号与前体编号不同，例如 C1272 对应 A509。序列差异记录为 V1259M、T1381A 和 D1472H，完整 VWF 仍以 P04275 和目标单替换构建。 |
| 1SQ0 B 链 | 受体预测输入沿用沉积的 288 aa 构建体，对应 P07359 17–304。沉积构建体含 N37D、N175D，PDB 的 B 链编号为 21、159。Cα 坐标覆盖 P07359 17–281，尾段和共价修饰的建模规则在 WT 预实验确定，所有 B 体系共用。 |

模板差异可用 [1SQ0 原始 PDB 的 REMARK 999](https://files.rcsb.org/download/1SQ0.pdb)及[实验结构 7A6O](https://www.rcsb.org/structure/7A6O)复核。1381 位多态性已有 GPIbα 结合研究。 [A/T1381 原始研究](https://pubmed.ncbi.nlm.nih.gov/17598011/)

映射表含 UniProt 前体编号、预测 FASTA 链内位置、mmCIF label 编号、PDB 编号及 Cα 覆盖状态。拓扑生成后补记每条链的模拟拓扑残基索引、PDB 编号、前体编号和糖链接点，后续原子选择均从这张映射表生成。

## 2. 先预测 WT，再生成匹配的初始构象

A 为游离 AIM-A1，分为 NAIM 1238–1271、A1 核心 1272–1458、CAIM 1459–1493。B 为同一 VWF 区段加 1SQ0 的 GPIbα 构建体。WT 为基线，R1306W、V1316M 为重点阳性参照，R1308C、S1310F、R1341W 为其他参照，V1314A、A1461D 为重点研究变异。V1316M 的两例患儿共用变异级模型，病例记录各自保留。

先在 ColabFold 环境中跑 WT 的有模板和无模板对照。以下选项可用 `colabfold_batch --help` 核对。两个模式各保留五个候选与原始置信度文件。

```bash
(
  set -e
  inputs="$VWD_TYPE2B_RUN/reference/prepared_v1"
  results="$VWD_TYPE2B_RUN/prediction/af2"
  mkdir -p "$results"
  colabfold_batch --help > "$results/colabfold_batch_help.txt"
  common=(--num-models 5 --num-recycle 3 --num-seeds 1 --random-seed 202601)
  colabfold_batch "${common[@]}" --model-type alphafold2_ptm \
    "$inputs/af2/A/WT.fasta" "$results/WT_A_without_templates"
  colabfold_batch "${common[@]}" --model-type alphafold2_ptm --templates \
    "$inputs/af2/A/WT.fasta" "$results/WT_A_with_templates"
  colabfold_batch "${common[@]}" --model-type alphafold2_multimer_v3 \
    "$inputs/af2/B/WT.fasta" "$results/WT_B_without_templates"
  colabfold_batch "${common[@]}" --model-type alphafold2_multimer_v3 --templates \
    "$inputs/af2/B/WT.fasta" "$results/WT_B_with_templates"
)
```

根据 WT 的叠合和构象检查，记录每类体系采用的模板选项、模板 ID、MSA 生成方式和数据库版本。同类体系用相同设置处理其余 FASTA。保留 A3M、运行配置、排名、pLDDT、PAE 和可用的 ipTM。低置信度区域可另存最多 12 次 recycles 的补充结果。 [ColabFold v1.6.1 CLI 参数](https://github.com/sokrypton/ColabFold/blob/v1.6.1/colabfold/batch.py)

AF3 独立预测同一批 A、B 蛋白。使用 AlphaFold Server 时按链输入序列，下载全部可用结构、置信度文件、排名及平台返回的输入与种子。使用本地 AF3 时，`reference/prepared_v1/af3/{A,B}/` 内的 JSON 已设置 `modelSeeds` 为 202601，运行时设 `--num_diffusion_samples=5`，使用已获得的官方权重和数据库。预测结果用于结构核查和补充初始构象。 [AF3 本地输入格式](https://github.com/google-deepmind/alphafold3/blob/main/docs/input.md)

1. 用 PyMOL 叠合共同 A1 核心的 Cα，记录 RMSD。体系 A 在 7A6O 核心上拼接预测的 NAIM、CAIM，保留可靠实验主链，补齐缺失原子与侧链，局部优化拼接处和异常接触。先恢复 1381T，再定义 WT 模板。
2. 通过 WT 短松弛和聚类选出紧凑、伸展两种构象。以 AIM-A1 接触数和末端距离描述，并保存初始快照及其选择依据。体系 B 使用两类经核查的相对受体取向。
3. 在每类修复后的 WT 蛋白骨架上分别运行 FoldX `RepairPDB` 和 `BuildModel`。`individual_list.txt` 使用 PDB 实际链和残基编号，例如只有链 A 已明确按前体编号重编时，R1306W 对应 `RA1306W;`。每种变异设置 `--numberOfRuns=5`，保留候选，按几何冲突和局部能量选择，再用正式力场最小化。可用 PyMOL 或 PDBFixer 修复缺失重原子。R1308C 的新 Cys 初始保持还原态，所有模型保留天然二硫键。 [FoldX RepairPDB](https://foldxsuite.crg.eu/command/RepairPDB) [FoldX BuildModel](https://foldxsuite.crg.eu/command/BuildModel)
4. 按原方案先用 CHARMM ACE 和 CT3 封端。CT3 对应 N-甲基酰胺，WT 预实验核对实际导出的末端化学结构，确认统一后再批量。模型序列复核使用对应 FASTA，牵引组只含两个端点残基本身的原子。 [CHARMM 末端补丁实现参考](https://github.com/Acellera/htmd/blob/main/htmd/builder/charmm.py)

## 3. 从游离体系构建糖链和复合物

**体系 A。** 在 CHARMM-GUI Glycan Reader & Modeler 为 T1248、T1255、T1256、S1263、T1468、T1477、S1486、T1487 配置相同的 O-连接双唾液酸化 core 1 糖链。核对 GalNAc-O-Ser/Thr、Galβ1–3GalNAc、Gal 上的 α2–3 唾液酸和 GalNAc 上的 α2–6 唾液酸。检查每个位点的占据、糖苷键、糖环、唾液酸电荷及重原子冲突。WT、R1306W、V1316M、V1314A、A1461D 另建无糖敏感性对照。

**体系 B。** 先取得合格的游离体系初始常规 MD 轨迹。均匀提取 WT 和各变异帧，把 1SQ0 的 A1 核心拟合到各帧并对 GPIbα 施加同一变换。重原子距离 <0.2 nm 计为冲突，优先选 AIM 及糖链的冲突原子数 ≤5 的帧，按 NAIM、CAIM 相对受体取向聚类，保留至少两种合理候选。优先从同一 WT 构象建出匹配的变异组。记录不可构建的初始构象和原因。

保持 1SQ0 实验结合几何，局部优化后检查受体方向、界面接触、原有二硫键、糖链与 AIM 位置。对受体上可可靠参数化且与界面有关的共价修饰统一保留，缺失坐标与修饰按 WT 确定的共同规则处理。分别为 VWF 与 GPIbα 保留独立链 ID。保存原始结构、修复结构、构象来源、糖链输入、原子映射和 CHARMM-GUI 原始归档。

## 4. WT 常规 MD 预实验和批量作业

对 WT A 和可构建的 WT B 分别用 Solution Builder 导出 GROMACS 包。用 CHARMM36m、兼容的 CHARMM 糖参数、CHARMM 修正 TIP3P、0.15 M KCl 并中和净电荷。pH 7.4 作为质子化设定，使用 PROPKA 辅助，人工核查 His 和替换附近残基。初始立方盒边长 15 nm，按蛋白和糖链范围增大盒子，保证溶质至盒边 ≥1.2 nm，且运行中可排除周期镜像接触。

将生成的拓扑和位置限制文件作为基底，核对下表参数和每阶段实际启用的 restraint 宏、重原子组及参考坐标。保留全套 `.top`、`.itp`、`.gro`、`.ndx`、`.mdp` 和展开后拓扑。

| 阶段 | 原方案拟定参数 |
| --- | --- |
| 最小化 | steepest descent，最多 50,000 步，`emtol=100` kJ·mol⁻¹·nm⁻¹。 |
| NVT | 310.15 K，125 ps，`dt=0.001` ps，125,000 步。蛋白和糖重原子位置限制 1000 kJ·mol⁻¹·nm⁻²。V-rescale，`tau-t=1` ps。 |
| NPT | 四段各 500 ps，`dt=0.002` ps，每段 250,000 步。蛋白及糖重原子位置限制依次为 500、100、10、0 kJ·mol⁻¹·nm⁻²。V-rescale 同前，C-rescale，1 bar，`tau-p=5` ps。 |
| 生产 | 200 ns，`dt=0.002` ps，100,000,000 步。Nosé–Hoover，`tau-t=1` ps。各向同性 Parrinello–Rahman，`tau-p=5` ps，1 bar，压缩率 4.5×10⁻⁵ bar⁻¹。无位置限制、外力或氢质量重分配。 |
| 相互作用与约束 | Verlet，初始 `nstlist=20`，邻域半径用缓冲容差决定。PME，`rcoulomb=1.2` nm，`fourierspacing=0.1` nm，`pme-order=4`。`vdw-modifier=Force-switch`，1.0–1.2 nm，`DispCorr=no`。含氢键 LINCS，`lincs-order=4`，`lincs-iter=1`，水用 SETTLE。 |
| 输出 | 生产压缩轨迹 10 ps 一帧，`nstxout-compressed=5000`。能量和日志每 2 ps，`nstenergy=1000`、`nstlog=1000`。检查点间隔 `-cpt 15` 分钟，`.cpt` 保留续算所需的状态。 |

下例从单个重复目录内执行。这里约定溶剂化坐标为 `input.gro`、索引为 `index.ndx`、拓扑为 `topol.top`，各阶段使用表中参数与当前拓扑匹配的 MDP。名字按实际导出的文件替换。每一段生成 TPR 后检查预处理日志，通过质量控制再提交下一段。

```bash
gmx grompp -f em.mdp -c input.gro -p topol.top -n index.ndx \
  -o em.tpr -po em.resolved.mdp -pp em.expanded.top
gmx mdrun -deffnm em -cpt 15

gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -n index.ndx \
  -o nvt.tpr -po nvt.resolved.mdp -pp nvt.expanded.top
gmx mdrun -deffnm nvt -cpt 15
```

NVT 设置 `gen-vel=yes` 并使用该重复的速度种子。后续阶段用 `gen-vel=no`、`continuation=yes` 和前一阶段的 `.gro`、`.cpt`。例如第一段 NPT 使用 `-c nvt.gro -t nvt.cpt`，`-r` 指向审核过的 restraint 参考。生产前检查 TPR 的温压耦合、糖键、约束和已关闭的位置限制。 [GROMACS MDP 选项](https://manual.gromacs.org/2024.6/user-guide/mdp-options.html) [gmx grompp](https://manual.gromacs.org/2024.6/onlinehelp/gmx-grompp.html)

```bash
gmx grompp -f prod.mdp -c npt4.gro -t npt4.cpt -p topol.top -n index.ndx \
  -o prod.tpr -po prod.resolved.mdp -pp prod.expanded.top
gmx mdrun -deffnm prod -cpt 15
```

同一阶段因时限或节点故障停止时，核对原 checkpoint 与相同输出前缀后续算。扩展已经完成的生产段可用 `gmx convert-tpr -extend` 追加指定 ps，再用原 checkpoint 接续。 [GROMACS 检查点及延长说明](https://manual.gromacs.org/2024.6/user-guide/managing-simulations.html)

```bash
test -s prod.cpt && gmx mdrun -deffnm prod -cpi prod.cpt -append -cpt 15
```

**预实验检查。** 核对温度、压力、密度、势能、LINCS、天然二硫键、糖苷键及溶质周期镜像最小距离。温度、密度和能量进入稳定区间后开始生产。镜像接触时增大盒子并重建，技术故障从检查点或同一参数复跑。记录真实构象变化、解离和无预期效应的轨迹。用匹配的拓扑检查 `gmx check -f prod.xtc` 和 `gmx mindist -pi` 等输出。

**批量执行。** 每个序列和体系先做 3 条各自平衡及生产的 200 ns 独立轨迹，紧凑态两条使用 202601、202602，伸展态一条使用 202603。目录名如 `V1314A_A_glyco_compact_rep01`。比较前后两个 100 ns、最后两个 50 ns 和独立重复之间的 AIM 接触、遮挡和核心 RMSD。游离采样不足时按共同规则延长比较组到 500 ns、1 μs，必要时 2 μs。≥500 ns 的轨迹先以去掉前 250 ns 为基线，再按实际稳定性和重复一致性确定共同分析窗。两类初始构象若持续存在系统差异，各补到至少 3 条独立重复并分层报告。

## 5. 轨迹对齐、AIM 遮挡和结合界面

先修复 PBC 下的完整蛋白和糖链，以 VWF 1272–1458 A1 核心主链拟合，每 10 ps 计算一帧。使用共同的前体到拓扑映射和原子集合。判断受体解离时保留连续的相对坐标和界面接触变化。

| 指标 | 计算口径 |
| --- | --- |
| 构象和 SASA | 分别保存核心及全 AIM-A1 RMSD，逐残基 Cα RMSF、Rg 和 SASA。SASA 探针 0.14 nm，分 NAIM、A1、CAIM 和界面。 |
| AIM 接触 | 以 <0.5 nm 重原子对定义接触，NAIM-A1、CAIM-A1 按唯一残基对计数，糖-A1 按唯一糖残基和蛋白残基对。占有率的分母为有效帧数。氢键供体、受体 ≤0.35 nm 且夹角 ≥150°，盐桥反电荷重原子最短距离 ≤0.4 nm。 |
| 局部相互作用 | 同样计算全部变异的位点周围 0.5 nm 接触和相对 WT 的占有率变化。重点检查 A1461D 的 CAIM-A1 局部电荷和 V1314A 的 A1 界面附近构象。 |
| 游离体系可及性 | 从 `interface_1sq0.tsv` 中选 `vwf_region=A1` 的唯一位点作为固定界面。每帧用 A1 核心叠合虚拟 GPIbα，统计 NAIM、CAIM 和糖链距受体 <0.2 nm 的唯一重原子。遮挡重原子数 >5 为遮挡帧，同时保存蛋白及糖各自的数量、界面 SASA 及移除 AIM 和糖之后的 SASA 差值。用 0.15、0.25 nm 重算敏感性。 |
| 公共 PCA、聚类 | 用等量采样的 WT 及变异帧和共同 Cα 拟合公共 PCA，输出 PC1、PC2 投影。AIM Cα RMSD 聚类初步截断 0.25 nm，保存代表簇帧并用 AIM 接触和末端距离标记构象。 |
| 已结合界面 | 核心拟合后比较 GPIbα 相对位移、界面主链 RMSD、界面 RMSF、固定参考接触保留率、实时接触、氢键、盐桥和埋藏面积。埋藏面积为两部分单独 SASA 之和减复合物 SASA。分别记录 A1、NAIM、CAIM、糖链对 GPIbα 的贡献及真实解离。 |

## 6. OpenMM AIM 牵引

从合格的紧凑、伸展轨迹选已松弛且无镜像接触的起始帧。同类构象使用共同的初始接触数和末端距离范围。用 Enhanced Sampler 的 OpenMM 导出文件核对 CHARMM36m、糖链参数、盐浓度和输入原子映射。

1. 把 Q1238 与 N1493 的残基质量质心连线沿 Z 轴排列。设有符号相对坐标 `z=z_C-z_N`，势能为 `k/2 × [z-(z0+v×t)]²`。用 `CustomCentroidBondForce` 或等价相对坐标实现，两个质心受到等大反向力，允许 A1 核心自由移动。检查封端原子、质量权重、时间单位、重启后牵引原点以及力的符号。 [OpenMM CustomCentroidBondForce](https://docs.openmm.org/8.2.0/api-python/generated/openmm.openmm.CustomCentroidBondForce.html)
2. 以 12×12×27 nm 盒起步，按牵引范围和镜像距离扩盒。27 nm 盒半长为 13.5 nm，原方案 14 nm 终点已超半盒。预实验用跨半盒快照确认 Z 坐标和力的连续性。先最小化和短 NPT 达到目标密度，再固定水盒做 NVT。温度 310.15 K、`LangevinMiddleIntegrator`、摩擦 1 ps⁻¹、2 fs、含氢键约束、PME 和 CHARMM 1.0–1.2 nm 力切换。用同一构型做单点能量对照，确认实际导入实现的切换形式。
3. 设 `k=50.208 kJ·mol⁻¹·nm⁻²`，`v=0.05 nm/ns=0.00005 nm/ps`，目标先为 14 nm，预实验必要时统一扩到 20 nm。单次牵引时长为 `(目标距离-z0)/0.05` ns。每 1 ps 保存力、实际和目标距离，每 10 ps 保存坐标。
4. WT、R1306W、V1316M、V1314A、A1461D 的两类构象各做 3 次预实验。确认事件算法、周期边界和共同分析距离。正式每序列每构象规划 10 次独立重复，共 160 次，合格且条件一致的预实验可计入。起始帧和速度种子逐次记录。
5. 保存原始力–位移曲线，力换算为 pN 时乘 1.66054。以虚拟点移动距离为积分变量，用梯形积分算功（kJ/mol）。展示可用 0.5 ns 移动平均，峰值采用预实验锁定的共同平滑窗口。按构象分层统计峰力、功、接触数、SASA、遮挡和共同距离范围。
6. NAIM、CAIM 各自以接触数低于初始稳定区间均值的 20% 且持续 ≥1 ns 定义解除。遮挡 ≤5 个重原子且持续 ≥1 ns 定义几何开放。分别报告起始已开放、首次达到事件标准和全程未达。保留首次解除及开放距离、开放前峰力、累计牵引功和共同距离范围内的开放比例。按非平衡模拟的相对指标解释。

## 7. 结合能、补充对接及机械解离

- **MM-PBSA。** 以同一复合物轨迹定义 GPIbα 及其共价修饰为受体，完整 AIM-A1 及其糖链为配体。稳定结合重复取生产末 100 ns 的共同稳定区间，每 0.5 ns 一帧，完整 100 ns 约 200 帧。记录实际区间和帧数，持续解离轨迹单独报告。先用匹配的 `.tpr`、`.top`、`.ndx` 和单帧验证分组、原子顺序、糖参数、电荷、CHARMM PB 半径和能量分解。可从官方示例的 CHARMM 半径处理方式起步，验证当前版本对完整糖链的覆盖。主 PB 条件为 0.15 M、溶质介电常数 2、溶剂 80、310.15 K，另以溶质 1 和 4 做敏感性。保存分项、每重复估计和相对 WT 的差值，表述为无构象熵项的相对结合能。含糖拓扑无法通过转换验证时记录该项缺口，可从独立无糖拓扑做敏感性分析。 [gmx_MMPBSA CHARMM 示例](https://valdes-tresanco-ms.github.io/gmx_MMPBSA/dev/examples/Protein_ligand_CHARMMff/) [PB 参数说明](https://valdes-tresanco-ms.github.io/gmx_MMPBSA/1.7.1/input_file/)
- **HADDOCK。** 仅用于实验模板无法建立、且能可靠参数化的补充构象。1SQ0 的 ≤0.5 nm 界面对应主动残基，邻近可接近表面残基作被动，所有变异使用同一约束。先生成 1000 个刚体构象，取 200 个柔性优化和水相精修，选择符合实验结合方向、冲突可控的构象。记录评分和几何核查。 [HADDOCK 2.4](https://www.bonvinlab.org/software/haddock2.4/)
- **补充的复合物机械解离。** A1 核心与 GPIbα 的质量质心沿 Z，初始盒 12×12×24 nm，`k=1999.952 kJ·mol⁻¹·nm⁻²`、`v=0.05 nm/ns`。其余模拟条件与 AIM 牵引相同。先 WT 和 V1316M 各 3 次确定共同终点及无镜像接触，再按每模型至少 5 次计划执行。固定参考接触保留率 <10% 持续 1 ns 初判解离，记录峰力、距离及功，作为非平衡机械稳定性指标。

## 8. 锁定参数、归档和病例级复核

预实验之后保存带版本的实际配置、变更理由和研究人员复核记录，再扩大批次。以下待定项沿用原方案的预实验决定方式。

- **FOLLOW-UP CONTRACT ITEM**　锁定 AF2 模板/MSA 策略、共同初始构象选择、受体缺失尾段与修饰、末端化学及实际力场文件校验值。
- **FOLLOW-UP CONTRACT ITEM**　记录无糖对照在 A/B 的配置和重复范围、技术 QC 与延长标准、共同稳定分析区间和完整 CHARMM 糖拓扑的 PB 处理。
- **FOLLOW-UP CONTRACT ITEM**　用 WT 及阳性参照锁定 SMD 共同终点、初始稳定区间、峰力平滑窗和事件规则，记录坐标及力的单点检查。

交付时保留预测、修复、糖化和建模输入输出，GROMACS 的 mdp/top/itp/gro/tpr/xtc/edr/cpt/log，OpenMM 的系统 XML、坐标、积分器、牵引脚本、状态及原始力数据。分析交付逐帧指标、独立重复汇总、代表 PDB、PyMOL 会话、环境和脚本，图件输出 PDF/SVG 及 ≥300 dpi PNG。调度或 Agent 自动化以已审核任务配置为准，核对上一步产物和 QC 后推进，保留每次实际调用、续算及人工干预记录。若评估自动化本身，用 WT、V1316M、V1314A、A1461D 的匹配输入和种子比较人工与 Agent 流程的成功率、干预次数、计算及人工耗时和关键数值。

模拟统计以每条独立重复为单位，汇总原始值、中心趋势、范围及相对 WT 的差值。牵引按构象分层，未发生事件保留状态并汇总事件比例和共同距离指标。研究组复核两种 VUS 的自抑制与已结合状态是否改变，再结合 8 例患儿的家系、出血、血小板动态、FVIII:C、RIPA、多聚体及同次 VWF:Act/VWF:Ag 检查。保留检查日期、方法、RIPA 浓度、感染、手术及治疗状态和缺失值。ClinVar、gnomAD、CADD 查阅前先复核转录本、基因组版本及等位基因。AlphaMissense 可按 UniProt 和蛋白位点查。致病性及分型按临床与功能证据复核，计算指标用于评估分子假说。 [ClinVar 下载](https://www.ncbi.nlm.nih.gov/clinvar/docs/downloads/) [gnomAD 下载](https://gnomad.broadinstitute.org/downloads) [CADD](https://cadd.bihealth.org/download) [AlphaMissense 预测下载](https://zenodo.org/records/8360242) [ClinGen VWD 专家组](https://clinicalgenome.org/affiliation/50051)

后续实验验证计划聚焦 WT、V1316M、V1314A、A1461D 的重组构建体和 GPIbα 结合。由实验组制定并确认 SPR 或 BLI、瑞斯托霉素诱导结合、全长或共表达、多聚体和剪切条件下黏附的实验设计。病例和功能数据按实际来源及完成状态归档。
