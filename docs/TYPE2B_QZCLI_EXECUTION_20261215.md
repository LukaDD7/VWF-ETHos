# Type 2B AIM MD/SMD 启智平台执行记录

本文记录代码与数据准备、作业规格生成和启智平台提交前检查。研究参数以 `protocols/type2b_aim_md_20261214/study.json` 及其服务器执行手册为准。

## 当前输入状态

已下载并校验 UniProt P04275、P07359 与 RCSB 7A6O、1SQ0，校验值见 `reference/prepared_v1/manifest.json`。`prepare_type2b_aim_inputs.py` 已生成 8 条 256 aa VWF 序列的 AF2 FASTA、16 份 AF3 JSON、残基映射和 73 对 1SQ0 界面接触。

尚无可运行 MD/SMD 的完整构建产物。新任务需要 AF2/AF3 结构结果、完整 1238–1493 AIM-A1 修复模型、人工审核的 WT 游离与复合物结构、八个位点糖基化、CHARMM-GUI GROMACS 参数包、紧凑/伸展构象、固定盒 OpenMM 系统 XML 和匹配坐标。旧 7A6O 小体系的归档轨迹是 Git LFS 指针，且不含 GPIbα 和本任务的糖链。

主工作区还保留有未提交的历史输入 `output/gromacs_md_a1_gpiba/`，其中 WT、R1308C、S1310F、R1341W 和 A1461D 有从 1SQ0 几何构建的 A1–GPIbα、CHARMM36m 拓扑和 20 ns 轨迹。对应结构只有 VWF PDB 506–703 与受体 PDB 1–265，没有 NAIM/CAIM 延伸和任务指定的糖链，变体面板也不完整。这些文件可作为方法核对和受体参数参考，不能直接提交为本研究批次。主工作区的 `structures/7A6O_AIM_A1_clean.pdb` 与旧变体模型覆盖 1262–1466，也未包含完整目标构建体 1238–1493。

## 运行器和失败现场

- `scripts/pipeline/run_type2b_aim_md.py` 顺序运行 EM、NVT、四段 NPT 和生产 MD。每个阶段生成 resolved MDP、展开拓扑、日志、坐标和 checkpoint，检查预处理参数与位置限制。失败后写入 `run_status.json` 并等待 7200 秒。
- `scripts/pipeline/run_type2b_aim_smd.py` 在审核过的 OpenMM `System` 和 PDB 坐标上，用质量加权 Q1238/N1493 质心沿 Z 方向执行 AIM 牵引。核对 PME、CHARMM 1.0–1.2 nm LJ 切换、盒长、牵引力场、温度和固定水盒，输出每 1 ps 力、每 10 ps 坐标、checkpoint 和功。坐标按 checkpoint 分段保存，恢复时只续接到最新 checkpoint，较新片段和多出的力/温度记录改名留档。失败后同样等待 7200 秒。
- 等待期间平台任务会保持运行状态并继续占用被分配资源。修复前需先读取 `run_status.json` 和日志。确认改动后的 run spec 哈希与输出目录一致后再重启。
- `make_type2b_aim_md_run_specs.py` 从审核过的体系清单生成 48 个常规 MD run spec。`make_type2b_aim_smd_run_specs.py` 从五种 pilot 序列的两种初始构象生成 30 个 SMD run spec。运行器拒绝覆盖已有任务输出。

MD 体系清单应按 `systems[variant][A|B]` 提供导出的体系目录、topology、index、MDP 目录，以及 `compact` 和 `extended` 的起始坐标。SMD 清单应按 `systems[variant].A.conformers[compact|extended]` 提供 `system.xml`、匹配的 PDB 坐标和链/残基映射。清单应存放在本地化任务输入目录，生成的 `specs/`、`runs/` 和模拟输出不要放入 Git。

## 启智账户和配额

调用 qzcli MCP 的认证检查时，当前运行环境返回缺少 OAuth refresh token，要求在已登录的平台终端运行 `qzcli login` 完成网页授权。登录后先刷新工作空间资源，再选择实际可访问的 `公共科研` 项目、支持所需软件和硬件的计算组，以及该项目对应的 HPC `predef_quota_id`。提交前查询计算组可用资源和项目点券；MCP 返回的 `raw`/`status_raw` 是平台状态核对依据。

MD/SMD 只有在输入包齐备和小型引擎检查通过后才提交。每个运行规格建立一个独立 HPC 作业，命令分别为：

```bash
python scripts/pipeline/run_type2b_aim_md.py --run-spec <MD_RUN_SPEC.json>
python scripts/pipeline/run_type2b_aim_smd.py --run-spec <SMD_RUN_SPEC.json>
```

通过 qzcli MCP 的 HPC 作业创建接口提供 `workspace`、`project`、`compute_group`、`predef_quota_id`、运行镜像、CPU/内存、名称和入口命令，并启用任务追踪。`qz_create_hpc_job` 没有单独的 GPU 数量参数，所以须先确认目标计算组的实际设备与该队列是否能将 GPU 交给 GROMACS/OpenMM。若只能使用 CPU，应重新核算牵引批次的运行时间后再提交。

## 巡检

提交后用 qzcli MCP 将每个返回的 job ID 加入追踪列表。每 30 分钟刷新 tracked jobs 状态，查看原始状态、运行时长、失败信息和项目资源使用。任务失败时先用任务详情和输出日志诊断，7200 秒保留期结束前修复 run spec 或 runner，再单独重提失败的 replicate。完成的重复不重跑。

本次暴露的 qzcli MCP 工具提供资源刷新、任务列表、详情和追踪查询，没有定时器或周期调度接口。因此，30 分钟检查需在具备认证的会话或平台侧调度工具中设置，MCP 本身不能创建持久巡检计划。未发现可直接复用的隔壁 `HW-SFT-RL-Eval` qzcli 提交记录。

## 未提交前检查

1. 取得用户登录授权，刷新并核对工作空间、公共科研项目、点券、计算组、镜像和配额。
2. 在 AlphaFold Server 提交 `docs/TYPE2B_AF3_PLATFORM_REQUESTS_20261215.md` 中列出的 JSON。保存结果和请求名映射。
3. 完成人工模板修复、变异模型、糖链和 CHARMM-GUI 拓扑；审核复合物取向、结构映射和 OpenMM 系统。
4. 对 WT A/B 做短程平衡预实验并通过温度、压力、密度、LINCS、糖键和周期镜像检查。锁定常规生产 MDP。
5. WT 和阳性参照做 AIM-SMD 预实验，核查 OpenMM 和力的单位、跨半盒坐标连续性、终点及共同分析窗口。
6. 生成 run specs，先在实际目标镜像做依赖、GROMACS GPU offload、OpenMM CUDA 和可续算测试，再提交批次。

输入端准备不代表模拟参数已经过服务器预实验校准。未知参数仍按服务器执行手册列出的 follow-up contract item 留待研究人员确认。
