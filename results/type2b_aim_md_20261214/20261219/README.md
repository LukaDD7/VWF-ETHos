# 2026-12-19 Type 2B WT A 运行快照

| 轨迹 | AF3 起始构象 | 用途和速度种子 | 已保存生产进度 | 帧数 |
| --- | --- | --- | ---: | ---: |
| `WT_A_extended_rep03` | WT A Model 0，CHARMM-GUI 作业 `9756165465` | 正式伸展态重复，`202603` | 2.670 / 200 ns | 268 |
| `WT_A_compact_pilot02` | WT A Model 1 坐标，沿用 Model 0 导出的参数 | 紧凑态验证，`202601` | 0.090 / 5 ns | 10 |

截至 15:36 UTC，两条轨迹各完成了 125 ps NVT 和四段 500 ps NPT，现均处于生产阶段。伸展态使用 Model 0 的 CHARMM36m 溶剂化体系，起跑前做了居中和能量最小化。紧凑态对 Model 1 重新溶剂化，双精度最小化的最大力为 98.7 kJ/(mol·nm)。[CHARMM-GUI 原始包](../../../reference/charmm_gui/WT_A/model_0_job_9756165465/README.md) · [运行来源](provenance.json)

两条轨迹在同一个公共科研项目的启智作业内各用一张 H200，优先级为 NORMAL。GROMACS 2024.6 的 Nosé–Hoover 生产阶段在 CPU 更新坐标，短程相互作用、大部分成键相互作用及 PME 在 GPU 计算。作业失败保留 120 分钟，平台状态每 30 分钟巡检一次。[启智作业](https://qz.sii.edu.cn/jobs/distributedTrainingDetail/job-b46a1455-c867-4f79-8864-49ee14195f2b?spaceId=ws-9dcc0e1f-80a4-4af2-bc2f-0e352e7b17e6)

## 快照文件

- 每份 XTC 从 0 ps 起，每 10 ps 保存 5,054 个蛋白和糖链原子。配套 GRO 是同一原子顺序的首帧。`.check.txt` 记录 GROMACS 的帧数和从 XTC 实际提取的末帧时间及步数。[采样时间和帧数](progress.tsv)
- 生产 MDP 保留 GROMACS 解析后的参数。运行来源记录原包、预处理输入和运行规格的 SHA-256，以及实际生产调度参数。原作业目录保留全盒平衡结果和续算检查点。[运行来源](provenance.json)
- 48 条正式 MD 中，1 条已进入生产，2 条 WT A 依赖紧凑态筛选，21 条 A 等待含糖变异体系，24 条 B 等待合格的含糖受体复合物。正式 AIM-SMD 等待通过验证的起始构象和固定盒 OpenMM 体系。[48 条台账](md48_ledger.tsv) · [SMD 操作](../../../docs/TYPE2B_AIM_MD_SERVER_RUN_20261214.md#6-openmm-aim-牵引)

```bash
sha256sum -c SHA256SUMS
gmx check -f WT_A_extended_rep03.xtc
gmx check -f WT_A_compact_pilot02.xtc
```

## 项目盘核对

| 项目盘 | 实测结果 | 可用空间 |
| --- | --- | ---: |
| `agentend2end` | 开发机的 GPFS 挂载可写，小文件写入和读回成功。当前公共科研项目的 H200 worker 在 15:33 UTC 查到该挂载缺失。 | 7.29 TiB |
| `project-public` | 当前 H200 worker 的个人项目目录为可写 GPFS，15:37 UTC 实测小文件写入和读回成功。 | 23.66 TiB |

当前作业的输出在个人 GPFS。本次快照从开发机归档到 `agentend2end` 的个人项目目录，项目内路径为 `lzy/vwf-type2b-aim-20261214/md_48_20261219/snapshots/20261219T153606Z/`。本启智项目的作业可以直写已验证的 `project-public` 项目盘。
