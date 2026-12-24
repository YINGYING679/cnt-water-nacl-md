# CNT(40,40) 盐水 NVT 与 Green–Kubo

在 Sheldon 用 bash /scratch/yingyiz94/CNT_NVT_reservoir_free/saltwater_NaCl/gk40/run.sh --submit 提交。
md.jobid 和 gk.jobid 分别记录模拟和分析数组。两数组均按 0–5 对应 0.2、1、2、3、4、5 M。CPU 任务通过 aftercorr 等待同下标的 GPU 任务成功完成。脚本重复执行会读取已有作业号。若 MD 已提交而 GK 提交失败，重新运行同一命令仅补交缺少的数组。

模拟沿用 300 K、10 ns、固定 0.9 nm 截断、2 fs 步长、4 fs 速度和 2 ps 坐标采样。装填取对应原水库 300–500 ns 平均占据，保留两个时刻的坐标并修复接缝近距离接触，装填和能量最小化记录见 ../series_40.csv 和 prepare_*.log。NVT_pme09/analysis 仍保存坐标分析结果及 MSD 对照。

每组 10 个 1 ns 分块，计算全管水分子质心、Na⁺ 和 Cl⁻ 轴向 VACF，以及包含离子交叉项的集体电荷电流 CACF。先积分原始关联，再在 10–20 ps 区间取均值。灰色窗口用于统一取值，收敛性需结合曲线判断。按几何体积 πR²L 归一化电导率。复用 ../gk10/correlate.py 中的 FFT，分批计算离子项以限制内存。

i40_*M 下按块写入 block0.npz 至 block9.npz，随后输出各物种曲线及 summary.csv。results.csv 随成功任务增加，六组齐全后产出 i40_Cl_CACF 与 i40_water_Na 两套 PNG、PDF。扩散系数及其 SEM 单位为 10⁻⁹ m²/s，电导率及其 SEM 单位为 S/m。若计算中断，只复用同一轨迹已有的块文件。重跑新轨迹前需另存旧分析目录。
