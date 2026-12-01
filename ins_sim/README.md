# 惯性组合导航仿真（陆用里程计 / 水下水速计 · DVL）—— 15 维卡尔曼滤波

## 目录

```
ins_sim/
├── 组合导航仿真汇报.pdf          汇报文档
├── matlab/                       ★ MATLAB 程序（主程序，UTF-8 编码，R2020a 及以后版本用）
│   ├── config_params.m           ★ 可调参数总表：误差模型、运行天数、观测噪声、滤波参数
│   ├── run_all.m                 一键运行全部方案 + 对比图
│   ├── main_land_odometer.m      程序 1：陆用 惯导/里程计 组合
│   ├── main_underwater.m         程序 2：水下 惯导/水速计、惯导/DVL 组合
│   ├── ins_kf_run.m              捷联解算 + 15 维 KF 主循环
│   ├── build_F.m                 15 维误差状态矩阵
│   ├── run_case.m                误差注入、观测生成、统计、存盘
│   ├── imu_error_params.m        IMU 误差（零偏/安装/标度/随机游走）
│   ├── traj_east.m traj_pos.m    真实轨迹（匀速向东）
│   ├── colored_noise.m           白噪声 / 一阶马尔可夫噪声
│   ├── plot_results.m plot_compare.m   画图
│   └── earth_param.m nav_const.m askew.m qmul.m rv2q.m q2mat.m a2qua.m m2att.m
├── results_matlab/               MATLAB 程序 30 天运行结果（Octave 8.4 运行；图 png、results.mat、CSV、summary.txt；.fig 在您自己的 MATLAB 中运行时生成）
├── matlab_GBK_R2019b及更早版本/   同一套 MATLAB 程序的 GBK 编码副本（R2019b 及更早版本用，避免中文乱码）
├── python/                       与 MATLAB 逐行对应的 Python 版本（numba 加速，可选）
└── results/                      Python 版本运行结果（含“载体系观测”扩展分析）
```

## MATLAB 使用

```matlab
cd matlab
run_all                          % 跑全部三种方案（Octave 实测每个方案约 40~50 分钟，MATLAB 更快）
main_land_odometer               % 只跑陆用
main_underwater('dvl')           % 只跑水下 DVL；'prop' 水速计；'both' 两者
P = config_params(); P.SIM.days = 10; main_underwater('both', P)   % 临时改参数
```

**所有可调参数集中在 `config_params.m`**：

| 分组 | 内容 |
|---|---|
| `P.SIM` | 运行天数 `days`（默认 30）、IMU 周期、滤波周期、随机种子 |
| `P.IMU` | 陀螺零偏 / 安装误差 / 随机游走 / 标度因数，加表零偏 / 安装误差 / 标度因数；`mode='3sigma'` 或 `'random'` |
| `P.INIT` | 初始对准误差：航向 20″、俯仰 3″、横滚 3″ |
| `P.LAND` | 东向速度 4 m/s、里程计误差 0.01 %、里程计噪声 0.02 m/s、观测坐标系 |
| `P.UW` | 东向速度 4 m/s、螺旋桨测速 0.1 m/s、洋流 0.05 m/s、DVL 0.02 m/s、噪声相关时间 |
| `P.KF` | 滤波初始方差与过程噪声 |

输出位于 `P.OUT.root`（默认 `matlab/results`），每个方案一个文件夹：
`1_attitude` 姿态、`2_velocity` 速度、`3_position` 位置、`4_horizontal_error_1nmi` 综合位置误差与 1 海里判据、
`5_bias_estimate` 零偏估计、`6_trajectory` 航迹，以及 `results.mat`、`results_hourly.csv`、`summary.txt`。

## Python 版本（可选）

```bash
pip install numpy scipy matplotlib numba
cd python
python land_odometer_ins.py              # 参数在 config.py
python underwater_ins.py --mode both
python land_odometer_ins.py --frame body # 载体系观测扩展分析
```

两个版本算法一致：在相同确定性输入下，MATLAB(Octave) 与 Python 输出差异 < 1e-10（位置）/ 1e-15 rad（姿态）。

## 间歇 DVL 观测（每天只有部分时段有 DVL）

在 `matlab/config_params.m` 第 5b 节设置（只对 DVL 方案生效，深度/天向观测全程保留）：

```matlab
P.DVLWIN.enable  = true;     % false = 全时段有 DVL
P.DVLWIN.windows = [0 2];    % 每行 [开始时刻/h 持续时长/h]；例 [8 2]、[0 2; 12 2]、[23 2]（跨零点）
P.DVLWIN.days    = 90;       % 仿真天数
P.DVLWIN.no_pos_update = false;  % true：速度更新时不修正水平位置（建议对比两种设置）
```

运行 `main_underwater('dvl')`，结果在 `results/underwater_dvl_window/`，
图中绿色竖条为有 DVL 的时段，`7_dvl_window_zoom` 为前 3 天局部放大。
判别方法：一天采样点数 N = 86400/dt，时段起点 S、长度 Q（采样点），
第 k 个采样点 M = mod(k − S, N)，M < Q 有 DVL，否则跳过水平量测更新（等价于观测矩阵乘 0）。
90 天、1 s 采样约需 1 GB 内存。
