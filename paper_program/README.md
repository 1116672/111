# 论文程序：长航时速度辅助惯导误差预算与器件指标反推

## 目录

```
paper_program/
├── 论文初稿_长航时速度辅助惯导误差预算与器件指标反推.docx   按《导航定位与授时》2026 模板撰写的初稿
├── figures_draft/        初稿中使用的插图
└── matlab/               ★ 全部 MATLAB 程序
    ├── paper_config.m          ★ 参数总表：航行条件、名义器件指标、滤波调谐、定位判据、扫描范围
    ├── run_paper_all.m         一键运行第 1~4 步，生成论文全部数据与插图
    ├── step1_error_budget.m    名义误差预算（表 2、图 2）
    ├── step2_mc_validation.m   100 次蒙特卡洛验证（图 1）
    ├── step3_inverse_design.m  器件指标反推（表 3~5、图 3、图 4）
    ├── step4_design_check.m    设计点蒙特卡洛核验
    ├── lincov_run.m            线性协方差分析核心（33 维真值模型 / 15 维闭环 KF）
    ├── lincov_truth_model.m    真值误差模型 Ft、Ht
    ├── lincov_filter_model.m   滤波器模型与调谐（与 ins_kf_run 一致）
    ├── lincov_horiz.m / lincov_horiz_c.m   水平位置方差 / 单位灵敏度系数
    ├── mc_one_run.m / mc_run.m 蒙特卡洛（完整非线性捷联解算 + 15 维闭环 KF）
    ├── ins_kf_run.m            捷联解算 + 卡尔曼滤波主循环（来自 30 天组合导航程序）
    └── 其余为工具函数
```

## 使用

```matlab
cd matlab
run_paper_all          % 结果存到 ../results，插图存到 ../figures（PNG 600dpi + EMF + FIG）
```

* 修改器件指标、航行天数、定位判据：只改 `paper_config.m`。
* `step2` 的 100 次蒙特卡洛最耗时；有并行计算工具箱时自动 `parfor` 并行。
* 匀速直线轨迹下蒙特卡洛 IMU 周期取 10 s（与 1 s 等价、快 10 倍）；换成含机动的轨迹时请把
  `C.CASE.dt_imu` 改为 0.01~0.1 s。

## 论文数据与程序的对应

| 论文内容 | 程序 | 输出文件 |
|---|---|---|
| 表 2 误差预算、图 2 | step1 | results/table_error_budget.csv、figures/fig1_error_budget |
| 图 1 蒙特卡洛验证 | step2 | results/mc_validation.mat、figures/fig2_mc_validation |
| 表 3 单项容许上限、图 3 | step3 (a)(b) | results/table_allowable_fixed_gain.csv、figures/fig3_single_sweep |
| 表 4 惯组等级 | step3 (c) | results/table_grade_vs_odometer.csv |
| 表 5 安装偏角与调谐耦合 | step3 (d) | 命令行输出、results/inverse_design.mat |
| 图 4 可行域 | step3 (e) | results/feasible_region.mat、figures/fig4_feasible_region |
