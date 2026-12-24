# CNT 分子动力学项目交接摘要

## 当前进度和作业

- 工作目录是 `/scratch/yingyiz94`，集群登录节点是 Sheldon。无水库项目位于 `CNT_NVT_reservoir_free/`，其中 `pure_water/` 和 `saltwater_NaCl/` 分开存放。
- 纯水 CNT(10,10)、(12,12)、(22,22)、(30,30)、(40,40) 的 10 ns 无水库 NVT 已完成。CNT(10,10) 另有固定截断的 50 ns 延长对照。
- 盐水 CNT(10,10) 第一批数组 `11195129` 中，0.2 M 在 `xgpu18` 上完成 10 ns，用时 15 分 49 秒。1、2、3、4、5 M 均在搭载 RTX PRO 6000 Blackwell 的节点上于第 0 步报 `CUDA error #218 / cudaErrorInvalidPtx`。
- 用户已在 Sheldon 终端将失败的五组重新提交到已验证可运行的 `xgpu18`，新数组号为 **`11203017`**，数组下标为 `1–5`。最后一次终端截图显示五组均为 `PENDING (Resources)`。截至 2026-12-22 15:40 CET，工作目录尚未出现新数组的日志。0.2 M 已有结果，继续使用原输出。
- 此 Codex 会话可访问 `/scratch`，创建 IPv4 或 IPv6 套接字时返回 `Operation not permitted`，因此无法解析 Slurm 内部控制节点 `xslurm12`。提升权限查询也失败。用户自己的 Sheldon 终端能查询和提交，无需分享凭据。

```bash
squeue -r -j 11203017 -o '%i %T %M %R'
sacct -j 11203017 --format=JobID,State,Elapsed,ExitCode,NodeList
```

## 原有水库模型与新增无水库模型

| 项目 | 原有水库 NPT | 无水库 NVT |
|---|---|---|
| 体系 | 刚性 armchair CNT 两端连水库，纯水和六种 NaCl 浓度 | 无水库、无封盖的轴向周期 CNT，纯水和 NaCl |
| 管径 | $i=6,8,9,10,12,22,30,40$ | $i=10,12,22,30,40$，盐水先做 $i=10$ |
| 时间 | 500 ns，通常分析 300–500 ns | 正式短跑 10 ns，汇总用 0–10 ns，CNT(10,10) 纯水还有延长对照 |
| 几何与压力 | 半各向同性 NPT，轴向 1 bar，横向盒长固定 | 固定盒 $(L_x,L_y,L_z)=(8.09400,8.362341,8.00000)$ nm，关闭压力耦合 |
| 浓度窗口 | CNT 中央 4.0 nm，远端水库取 2.0 nm slabs | CNT 中央 4.0 nm 做占据和浓度比较，完整 8 nm 周期管用于轴向 MSD |

无水库碳管一次建立完整的 8.000 nm 周期结构，含 33 个轴向晶格重复，轴向间距比参考晶格缩短约 1.43%。装填数量取有水库 NPT 在 300–500 ns 内中央 4 nm 平均占据的两倍并四舍五入。Na⁺ 与 Cl⁻ 数量相同。CNT(10,10) 盐水初始流体坐标取自平衡段内两个不同的快照，各装填一半并检查周期接缝间距。名义盐度标记沿用上游参考水库的浓度。

GROMACS 版本为 2025.1。共用的主要设置是 300 K、2 fs 积分步长、SPC/E + SETTLE、碳原子在三个方向冻结、velocity-rescale $\tau_T=0.5$ ps。正式无水库比较采用 PME 实空间库仑截断 0.9 nm、LJ 截断 0.9 nm 和 `-notunepme`。日志中的 Verlet 邻居列表半径 `rlist` 可以大于 0.9 nm。坐标每 2 ps 写入 `.xtc`。盐水 CNT(10,10) 另设 `nstvout = 2`，每 4 fs 保存全体系速度到 `.trr`。

## 纯水无水库 NVT 结果

以下均采用 0–10 ns 和固定库仑截断 0.9 nm。$D_z$ 的单位为 $10^{-9}\,\mathrm{m^2\,s^{-1}}$，误差为 1 ns 分块 SEM。

| CNT | 半径 R (nm) | 8 nm 水分子数 | 中央 4 nm 平均水数 | Cw (M) | Cw/Cw,bulk | Dz ± SEM | Dz/Dxy,bulk | 水 deficit length (nm) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (10,10) | 0.6781 | 183 | 91.44 | 26.28 | 0.47970 | 2.383 ± 0.049 | 0.862 | 0.1764 |
| (12,12) | 0.8137 | 304 | 152.08 | 30.35 | 0.55379 | 2.626 ± 0.021 | 0.950 | 0.1815 |
| (22,22) | 1.4916 | 1,390 | 694.78 | 41.26 | 0.75078 | 2.760 ± 0.019 | 0.998 | 0.1859 |
| (30,30) | 2.0340 | 2,814 | 1,406.77 | 44.93 | 0.81607 | 2.886 ± 0.014 | 1.044 | 0.1871 |
| (40,40) | 2.7120 | 5,294 | 2,646.13 | 47.54 | 0.86040 | 2.873 ± 0.018 | 1.039 | 0.1893 |

CNT(10,10) 原水库 NPT 对照为中央 4 nm 平均 91.57 个水分子，$D_z=2.334\pm0.018$，水 deficit length 0.1762 nm。固定截断延长对照的 10–50 ns 平均 $D_z=2.357$。启用 PME tuning 的对照日志记录实空间截断 1.344 nm，0–10 ns 的 $D_z=2.401\pm0.037$。

**窗口核对。** CNT(10,10) 正式轨迹目录自身的 `analysis/summary.json` 是早期 5–10 ns 结果，表中数值来自同一轨迹的 0–10 ns 复算。复算文件位于 `/tmp/cnt1010-full-trajectory.D2j0yj/NVT_pme09/analysis/summary.json`。如果临时目录被清理，可在 `analyze.py` 中用 `--nvt-dir` 指向 `NVT_pme09`，并加上 `--from-ns 0 --end-ns 10 --block-ns 1 --expected-rcoulomb 0.9` 复算。其余四个纯水管径的 `NVT_pme09/analysis/summary.json` 已是 0–10 ns。

已有纯水三联图 `pure_water/pure_water_NVT_Cw_Dz_deficit_abc_0_10ns.pdf`，包含径向 $C_w$、径向分组的 $D_z$ 和随 CNT 半径变化的水 deficit length。三个较宽管径 (22,22)、(30,30)、(40,40) 的浓度比对 $1/R$ 做固定截距为 1 的线性拟合，换算得到参考 $\delta_\infty\approx0.1868$ nm。纯水 CNT(10,10) 的结构图在对应轨迹目录中的 `cnt_10_10_pure_water_10ns_vmd.png`，末帧结构是 `nvt.gro`。

## 盐水 CNT(10,10) 装填和首组结果

| 标称参考水库浓度 (M) | 8 nm 水分子数 | NaCl 对数 | 8 nm 初始几何平均 NaCl 浓度 (M) |
|---:|---:|---:|---:|
| 0.2 | 183 | 0 | 0 |
| 1 | 182 | 0 | 0 |
| 2 | 181 | 0 | 0 |
| 3 | 180 | 1 | 0.14370 |
| 4 | 178 | 2 | 0.28740 |
| 5 | 177 | 2 | 0.28740 |

已完成的 0.2 M 组对应 5001 帧坐标和约 56.37 GB 速度轨迹。0–10 ns 内中央 4 nm 平均水分子数 91.483，$C_w=26.2924$ M，浓度比 0.48118，$D_{z,w}=2.405\pm0.045$（单位同上），扩散比 0.90270，水 deficit length 0.17590 nm。该组按装填规则含 0 对 NaCl，离子 $D_z$ 留空。3–5 M 也只有 1–2 对离子，离子扩散和电导率须按探索性估计解读并检查统计稳定性。

## 分析口径、存储和续接

- 用完整管内周期展开后的轴向位移计算 MSD，按径向停留条件筛选，时间原点每 20 ps 取一次，拟合滞后 20–200 ps，使用 $D_z=\frac12\,\mathrm d\mathrm{MSD}_z/\mathrm dt$。浓度比和扩散比以对应原水库实测体相值为基准。
- 用 $C_s=\rho_s/0.602214076$ 从 nm⁻³ 转成 M，$K_s=C_s^{\mathrm{CNT}}/C_s^{\mathrm{bulk}}$，$\delta_{\theta,s}=\tfrac R2(1-K_s)$。等效盐浓度取 $C_{\mathrm{salt}}=(C_{\mathrm{Na^+}}+C_{\mathrm{Cl^-}})/2$。固定总装填量使无水库浓度及 deficit length 受 NPT 初始化约束，中央 4 nm 的占据仍随轨迹波动。
- `.xtc` 支持 $C$、MSD $D_z$、浓度比、扩散比和 deficit length。现成电导率脚本从 `.xtc` 做轴向 Einstein–Helfand 估计。VACF 和 Green–Kubo 电流自相关需要高时间分辨率速度，当前保存的 `.trr` 可作输入，相关计算尚未产出正式结果。纯水对照目前统一用 MSD。
- 参考论文 `Ion_Density_Profiles_in_Nano_Confinement_5_18.pdf` 的狭缝输运为 10 ns，高频速度间隔 4 fs。早期稿 SI S5.2 记载体相参考包括纯水，保存速度间隔 20 fs。正文 Figure 2 的狭缝纯水报告浓度、占据和 deficit length，所查版本的 SI 用 NaCl 中 Cl⁻ 展示 VACF 示例。
- 估算五个管径各六组、全体系 4 fs 速度合计 **8.02 TB**，仅保存每 2 ps 坐标约 **5 GB**。正式速度轨迹生成前 `/scratch/yingyiz94` 最近实测约 **2.57 TB**。个人配额 30 TB 尚未验证。后续四种管径如果只需要坐标类指标，可单独决定哪些组值得做高频速度分析。
- 数组 `11203017` 完成后，逐组检查 `NVT_pme09/analysis/summary.json`，汇总水、Na⁺、Cl⁻ 和等效盐数据。再评估哪些离子结果有足够采样，以及是否扩展到 $i=12,22,30,40$。

## 文件索引和论文记录

| 内容 | 路径 |
|---|---|
| 原水库纯水和盐水 | `/scratch/yingyiz94/CNT_NPT/`、`/scratch/yingyiz94/CNT_NPT_NaCl_rigid_only/` |
| 无水库绝对路径 | `/scratch/yingyiz94/CNT_NVT_reservoir_free/` |
| 盐水构建、提交、主分析 | `saltwater_NaCl/build_cnt10_saltwater_8nm.py`、`saltwater_NaCl/run_cnt10_saltwater_8nm_10ns.sh`、`saltwater_NaCl/analyze_cnt10_saltwater.py` |
| 现成离子电导率估计 | `saltwater_NaCl/analyze_cnt10_conductivity.py` |
| 每组输入与结果 | 根目录有 `setup.json` 和 `EM/em.gro`。正式目录 `NVT_pme09/` 内有 `nvt.mdp`、`nvt.tpr`、`nvt.gro` 和 `analysis/summary.json`。 |
| 盐水 0.2 M 结果 | `saltwater_NaCl/cnt_10_10_NaCl_0p2M_periodic_8nm/NVT_pme09/analysis/summary.json` |
| 原项目 GitHub 与参考 builder | `YINGYING679/cnt-water-nacl-md`、`Haoyuan888/NanoFluidBuilder` |

论文编排时，正文 Section 2.2 已定义浓度、浓度比、deficit length、$S(q)$ 与 MSD。SI 草稿的 S1 是体系几何和装填组成，S2 是动力学设置，S3 是 LJ 参数和电荷，S4 是分块分析和扩散报告条件，S5 是补充分配和结构数据。Table S1–S4 对应已讨论的纯水几何和组成、盐水组成、MD 设置、力场四张表，Table S5–S8 是纯水和盐水中水、Na⁺、Cl⁻ 的扩散数据，Table S9 是纯水 deficit length。结构因子 $S_{\max}=2.85$ 作为经验筛查阈值。相关图文已把结构状态的措辞限定为 crystal/solid-like 或 liquid-like。
