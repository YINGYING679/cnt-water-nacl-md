# 独立体相参考模拟

在 Sheldon 执行 bash /scratch/yingyiz94/CNT_NVT_reservoir_free/bulk_reference/run_bulk.sh --submit 。md.jobid 和 gk.jobid 分别记录 GPU 与 CPU 数组，顺序为 pure、0p2M、1M、2M、3M、4M、5M。重复运行命令会显示已记录的作业号，不会重复提交。

采用 gmx solvate -cs spc216.gro -box 4.54 4.54 4.54 -o pool.gro 建水盒，build.py 随机选取水和离子位点，最小初始离子间距 0.34 nm。使用与 CNT 盐水一致的 SPC/E 和 NaCl 力场。六组盐水装填来自用户提供的 S5.2，纯水 3000 个水分子为本项目选择。各组 setup.json 记录随机种子和装填。prep.sh 完成 EM 并生成 warm.tpr。smoke.sh 在临时目录用缩短的各阶段检查文件衔接，不产生正式数据。

10 ns 生产前先在 300 K 固定体积预平衡 0.5 ns，再以 1 bar、C-rescale、各向同性 NPT 平衡 1 ns。生产使用 NPT 末帧盒子，2 fs 积分、20 fs 速度、1 ps 坐标、0.2 ps 去除总质心平移。未计算黏度或有限电场电导率。先检查 npt_diagnostics.xvg 的密度、体积及 prod_diagnostics.xvg 的温度、压力，再判断是否用于插值。bulk_GK.csv 中 Csalt_M 为生产阶段实际盒子浓度，非名义标签，不对未覆盖的浓度外推。

每组 analysis 目录包含物种速度自相关、离子集体电流自相关、运行积分、分块估计和汇总。水使用分子质心，电流为 e 乘 Na 速度之和减 Cl 速度之和，包含全部交叉项。对三个方向取平均。每个 1 ns 块有 50000 帧，末端点仅用于完整性检查。对累计梯形积分在 10–20 ps 区间取均值。扩散系数及 SEM 单位 10⁻⁹ m²/s，电导率及 SEM 单位 S/m。每组结果完成后写入 bulk_GK.csv。低盐离子采样和积分稳定性需另行核查。

sampling.py 使用既有 CNT(10,10) 的六组速度缓存，每 5 帧抽一帧，比较 4 fs、20 fs 同窗口结果。CNT10_sampling.csv 中 current 指电导率，最后一列用原 4 fs 相关曲线每 5 点取样，相当于平均全部 5 种时间原点相位。该测试只评估已有 CNT 轨迹的时间采样影响。
