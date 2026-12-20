# Type 2B CHARMM-GUI 网页构建交接

## 本轮交付

为七个 VWF 变异的游离 AIM–A1（体系 A）分别构建紧凑态和伸展态，共 **14 个 CHARMM-GUI 作业、14 份 GROMACS 原包**。计算端用每份紧凑态回包启动两个独立速度种子的副本，用每份伸展态回包启动一个副本，共 21 条 200 ns MD。变异 AF3 可同步做独立结构核查。 [下载并解压 PDB 输入 ZIP](../results/type2b_aim_md_20261214/20261220/Type2B_A_CHARMM_GUI_starts_20261220.zip)

| 变异 | 紧凑态上传文件 | 伸展态上传文件 |
| --- | --- | --- |
| V1314A | `V1314A_A_compact.pdb` | `V1314A_A_extended.pdb` |
| A1461D | `A1461D_A_compact.pdb` | `A1461D_A_extended.pdb` |
| R1306W | `R1306W_A_compact.pdb` | `R1306W_A_extended.pdb` |
| R1308C | `R1308C_A_compact.pdb` | `R1308C_A_extended.pdb` |
| S1310F | `S1310F_A_compact.pdb` | `S1310F_A_extended.pdb` |
| V1316M | `V1316M_A_compact.pdb` | `V1316M_A_extended.pdb` |
| R1341W | `R1341W_A_compact.pdb` | `R1341W_A_extended.pdb` |

第一份可从 `V1314A_A_compact.pdb` 开始，导出后即回传，计算端可在其他作业构建期间先核对。ZIP 另含 `WT_A_compact.pdb` 和 `WT_A_extended.pdb` 两份 WT 对照。紧凑与伸展骨架分别取自 WT Model 1 的 4.80 ns 帧和 Model 0 的 9.15 ns 帧。现有 WT 正式伸展态使用 CHARMM-GUI 作业 `9756165465`，WT 正式紧凑态使用已构建的本地含糖体系。本轮网页清单为表中的 14 份变异输入。 [WT 原包与设置](../reference/charmm_gui/WT_A/model_0_job_9756165465/README.md)

## 每份 PDB 的网页操作

1. **读取 PDB。** 登录 CHARMM-GUI，在 Glycan Reader & Modeler 上传表里的一份 PDB，保留蛋白链 A（VWF 前体 Q1238–N1493）。如果界面显示的链段是 `PROA` 或残基被重编，按上传文件核对链、残基编号和残基名，记录实际映射。 [Glycan Reader & Modeler](https://www.charmm-gui.org/?doc=input/glycan)
2. **给八个位点加同一种双唾液酸化 core 1 O-糖。** Thr 连接 `OG1`，位点为 **T1248、T1255、T1256、T1468、T1477、T1487**。Ser 连接 `OG`，位点为 **S1263、S1486**。每个位点先把 GalNAc 以 α-O 键接到 Ser/Thr，再把 Gal 以 β1→3 接到 GalNAc。一颗 Neu5Ac 以 α2→3 接到 **Gal**，另一颗以 α2→6 接到 **GalNAc**。ZIP 中的 `WT_A_glycan_sites.tsv` 可用于逐项核对。原 WT 作业的 `glycan_mod.yml` 将每条糖写成下列结构。

   ```text
   1 AGALNA
   2 - 13B: BGAL
   3 - - 23A: ANE5AC
   4 - 26A: ANE5AC
   ```

3. **设端基、二硫键和质子化。** VWF 的 N 端 Q1238 用 `ACE`，C 端 N1493 用 `CT3`（N-甲基酰胺）。保留天然 **C1272–C1458** 二硫键。R1308C 的 C1308 保持还原态游离巯基。质子化设定为 pH 7.4，记录实际 His 形态和变异附近的调整。已核验的 WT 原包中 H1268、H1322、H1326、H1419 为 `HSD`（ND1 质子化）。 [研究手册 §2–4](TYPE2B_AIM_MD_SERVER_RUN_20261214.md#2-先预测-wt再生成匹配的初始构象)
4. **建立水盒并导出。** 把糖化后的体系带到 Solution Builder，也可在 Solution Builder 的 PDB Reader 内完成同样的糖链设置后直接继续。选择 **CHARMM36m、CHARMM 糖参数、CHARMM 修正 TIP3P、0.15 M KCl 并中和**。初始立方盒边长 **150 Å**，居中后给包括糖链的溶质留至少 **12 Å** 边距，必要时加大盒子。温度设为 **310.15 K**，氢质量重分配（HMR）关闭。最终选择 **GROMACS** 并下载完整项目压缩包。 [Solution Builder](https://www.charmm-gui.org/?doc=input/solution)

## 回传原包和作业号

- 每完成一个作业就回传该作业的原始 `charmm-gui.tgz`。文件可命名为 `V1314A_A_compact_charmm-gui.tgz`，或保留原文件名并放在以变异、构象命名的目录内。归档应包含整套 `gromacs/`，其中有 `step3_input.gro`、`topol.top`、`toppar/`、`index.ndx` 及生成的 MDP，还应保留外层原始建模文件。
- 每份原包附一行记录，填写 **上传的 PDB 文件名、CHARMM-GUI job ID、原包附件或可读取的路径**。盒尺寸、质子化、残基编号若有调整，一并记录实际值和对应作业。遇到界面报错，记录出错步骤和页面原文，其他已完成的包可以继续回传。
- 计算端收到后核验输入序列、八条糖链的连接与手性、二硫键、端基、坐标和拓扑，并用任务书的 MDP 做 GROMACS 预处理。B 组等 WT 复合物界面、受体尾段及修饰核对后另交接。SMD 从平衡后的构象建固定长盒 OpenMM 体系。 [48 条台账](../results/type2b_aim_md_20261214/20261220/md48_ledger.tsv) · [SMD 任务书 §6](TYPE2B_AIM_MD_SERVER_RUN_20261214.md#6-openmm-aim-牵引)

输入坐标来自 WT 短轨迹及匹配骨架上的 FoldX 建模。AF3 衍生坐标随 ZIP 附有来源记录和 AlphaFold Server Output Terms of Use。 [条款](../results/type2b_aim_md_20261214/20261220/terms_of_use.md)
