# Type 2B WT A 的 CHARMM-GUI 输入

七个变异的紧凑态、伸展态构建使用短轨迹筛出的起点。[A 组变异的 CHARMM-GUI 网页交接](../../../docs/TYPE2B_CHARMM_GUI_A_HANDOFF_20261220.md)

下载并解压。先上传 `WT_A_model_0.pdb` 建第一套游离 WT AIM–A1，模型 1 用 `WT_A_model_1.pdb` 单独建一个任务。PDB 的 VWF 链为 A，按前体编号覆盖 1238–1493。包内附有 `WT_A_glycan_sites.tsv` 和操作说明。 [下载输入 ZIP](https://github.com/LukaDD7/VWF-ETHos/blob/codex/type2b-aim-md-20261214/reference/charmm_gui/WT_A/WT_A_CHARMM_GUI_inputs.zip)

**AlphaFold Server Output Terms of Use 适用于这些衍生坐标。** 衍生模型保留 7A6O 实验主链并恢复 T1381，从 AF3 WT A 模型 0、1 补齐两端，按 VWF 前体编号重编并局部松弛。ZIP 内的 `terms_of_use.md` 是 AF3 导出随附的条款。 [原始 AF3 结果](https://github.com/LukaDD7/VWF-ETHos/blob/fb6f7e8d1acc01d3c3f9f5dd30cd509867e4f8f4/prediction/af3/README.md) · [平台条款](https://alphafoldserver.com/output-terms)

## 网页操作

1. **上传蛋白。** 登录后打开 Glycan Reader & Modeler，选择上传本地 PDB 并保留链 A。选择残基时对照原始 PDB 的前体编号。 [Glycan Reader & Modeler](https://www.charmm-gui.org/?doc=input/glycan)
2. **添加八条相同的 O-糖链。** 每个位点用双唾液酸化 core 1。起始 GalNAc 以 α-O 键接到 Ser/Thr，在 GalNAc 上加 Galβ1–3 和 Neu5Acα2–6，再在 Gal 上加 Neu5Acα2–3。

   | 链 A 位点 | 蛋白连接原子 |
   | --- | --- |
   | T1248、T1255、T1256、T1468、T1477、T1487 | Thr OG1 |
   | S1263、S1486 | Ser OG |

3. **加端基、溶剂和盐。** 把糖化后的结构带到 Solution Builder。也可在 Solution Builder 的 PDB Reader 中完成糖链设置后直接继续。保留 C1272–C1458 二硫键，N 端选 ACE，C 端选 CT3（N-甲基酰胺）。研究的质子化设定为 pH 7.4。使用 CHARMM36m、CHARMM 修正 TIP3P、150 Å（15 nm）立方盒和 0.15 M KCl，并将净电荷中和。溶质至盒边至少留 12 Å。 [Solution Builder](https://www.charmm-gui.org/?doc=input/solution)
4. **导出 GROMACS。** 在最终页面选 GROMACS，下载完整的原始压缩包。可用 `WT_A_model_0_charmm-gui.tgz` 和 `WT_A_model_1_charmm-gui.tgz` 标记，发回原包或给出工作区路径。包回收后按研究执行手册核对糖苷键、端基和质子化，再开始 WT A 预实验。 [研究执行手册](https://github.com/LukaDD7/VWF-ETHos/blob/fb6f7e8d1acc01d3c3f9f5dd30cd509867e4f8f4/docs/TYPE2B_AIM_MD_SERVER_RUN_20261214.md)
