function C = paper_config()
% =====================================================================
%  论文程序参数总表
%  《长航时速度辅助惯导的线性协方差误差预算与器件指标反推》
% =====================================================================
%  * 所有器件指标均为 1σ（任务表格中惯组误差为 3σ 值，这里已除以 3）。
%  * 修改名义指标、航行条件、定位判据、扫描范围，只需改本文件。
% =====================================================================

%% 1. 航行条件 ---------------------------------------------------------
C.CASE.name        = 'land_odometer';
C.CASE.lat0_deg    = 34;      % 起点纬度
C.CASE.lon0_deg    = 108;     % 起点经度
C.CASE.h0_m        = 400;     % 高度
C.CASE.ve_mps      = 4.0;     % 东向匀速 [m/s]
C.CASE.days        = 30;      % 航行天数
C.CASE.kf_period   = 10;      % 滤波/观测周期 T [s]
C.CASE.dt_imu      = 10;      % 蒙特卡洛非线性仿真 IMU 周期 [s]
                              % 匀速直线无机动时真实角速度/比力为常值，单子样更新无圆锥/划桨误差，
                              % 10 s 与 1 s 结果等价且快 10 倍；含机动轨迹时请改为 0.01~0.1 s
C.CASE.obs_frame   = 'body';  % 'body'：里程计测载体前向速度 + 侧向/天向零速约束（实际系统）
                              % 'nav' ：导航系直接观测东/北速度（简化模型）
C.CASE.save_period = 3600;    % 输出间隔 [s]

%% 2. 名义器件指标（1σ） ----------------------------------------------
%    键名                     名义值        单位         中文名
C.SPEC.att_level   = 3/3;     % ″      初始水平对准误差（俯仰/横滚）
C.SPEC.att_heading = 20/3;    % ″      初始航向对准误差
C.SPEC.gyro_bias   = 0.006/3; % °/h    陀螺零偏
C.SPEC.gyro_arw    = 4e-5/3;  % °/√h   陀螺角随机游走
C.SPEC.gyro_scale  = 3/3;     % ppm    陀螺标度因数误差
C.SPEC.gyro_mis    = 6/3;     % ″      陀螺安装误差
C.SPEC.acc_bias    = 10/3;    % μg     加速度计零偏
C.SPEC.acc_scale   = 10/3;    % ppm    加速度计标度因数误差
C.SPEC.acc_mis     = 6/3;     % ″      加速度计安装误差
C.SPEC.acc_vrw     = 0;       % μg/√Hz 加速度计速度随机游走（表中未给）
C.SPEC.vel_scale   = 0.01/3;  % %      里程计刻度系数误差
C.SPEC.vel_noise   = 0.02;    % m/s    里程计测速噪声（1 Hz 采样标准差）
C.SPEC.gyro_rrw    = 0;       % °/h/√h 陀螺零偏随机游走（零偏不稳定性，表中未给）
C.SPEC.odo_mis     = 0;       % ″      里程计与惯组安装偏角（俯仰/航向，表中未给）
C.NHC_NOISE_MPS    = 0.02;    % m/s    侧向/天向零速约束噪声（1 Hz 标准差）

% 名义值为 0 的项，计算单位灵敏度时用的参考值
C.SPEC_REF_ZERO.acc_vrw  = 5;
C.SPEC_REF_ZERO.gyro_rrw = 1e-3;
C.SPEC_REF_ZERO.odo_mis  = 60;

% 误差源中文名、单位（用于表格和图例）
C.SRC_INFO = {
  'att_level',   '初始水平对准误差',     '″';
  'att_heading', '初始航向对准误差',     '″';
  'gyro_bias',   '陀螺零偏',             '°/h';
  'gyro_arw',    '陀螺角随机游走',       '°/√h';
  'gyro_scale',  '陀螺标度因数误差',     'ppm';
  'gyro_mis',    '陀螺安装误差',         '″';
  'acc_bias',    '加速度计零偏',         'μg';
  'acc_scale',   '加速度计标度因数误差', 'ppm';
  'acc_mis',     '加速度计安装误差',     '″';
  'acc_vrw',     '加速度计速度随机游走', 'μg/√Hz';
  'vel_scale',   '里程计刻度系数误差',   '%';
  'vel_noise',   '里程计测速噪声',       'm/s';
  'gyro_rrw',    '陀螺零偏随机游走',     '°/h/√h';
  'odo_mis',     '里程计安装偏角',       '″';
  'nhc_noise',   '零速约束噪声',         'm/s'};

%% 3. 滤波器调谐（按名义指标；反推时可选“固定增益”或“匹配调谐”） --------
C.KF.acc_bias_rw_ug_rth    = 0.05;   % 加表零偏随机游走 [μg/√h]
C.KF.gyro_bias_rw_dph_rth  = 1e-5;   % 陀螺零偏随机游走 [°/h/√h]
C.KF.acc_vrw_floor_ug_rtHz = 2.0;    % 加表噪声下限（吸收未建模误差）
C.KF.p0_vel_mps            = 0.05;
C.KF.p0_pos_m              = 5.0;

%% 4. 定位指标判据 ------------------------------------------------------
C.TARGET.radius_m = 1852;    % 1 海里
C.TARGET.k_drms   = 2;       % 2DRMS（约 95% 概率）≤ 1 海里

%% 5. 蒙特卡洛 ----------------------------------------------------------
C.MC.n_runs = 100;
C.MC.seed0  = 1000;

%% 6. 指标反推扫描 ------------------------------------------------------
% 惯组等级扫描：陀螺零偏 [°/h]（加表零偏、ARW 按比例同步缩放）
C.SWEEP.gyro_bias_grid = [0.001 0.002 0.005 0.01 0.02 0.05 0.1 0.2 0.5];
C.SWEEP.acc_per_gyro   = (10/3)/(0.006/3);   % 加表零偏/陀螺零偏 比例 [μg per °/h]
C.SWEEP.arw_per_gyro   = (4e-5/3)/(0.006/3); % ARW/陀螺零偏 比例
% 可行域：陀螺零偏随机游走（零偏稳定性）× 里程计刻度系数
C.SWEEP.rrw_grid       = logspace(-6, -3, 13);  % [°/h/√h]
% 单项扫描（其余保持名义值，滤波器匹配调谐）
C.SWEEP.single.gyro_bias   = [0.002 0.005 0.01 0.02 0.05 0.1 0.2 0.5 1];
C.SWEEP.single.acc_bias    = [3.3 10 30 100 300 1000];
C.SWEEP.single.att_heading = [6.7 20 60 180 600];
C.SWEEP.single.gyro_arw    = [1.3e-5 1e-4 1e-3 5e-3 0.01 0.02];
C.SWEEP.single.gyro_rrw    = [1e-5 3e-5 1e-4 3e-4 1e-3 3e-3];
C.SWEEP.single.odo_mis     = [5 10 20 40 80 160 320];
% 安装偏角与滤波器零偏随机游走调谐的耦合：滤波器假设的陀螺零偏随机游走 [°/h/√h]
C.SWEEP.mis_vs_tune       = [1e-5 3e-5 1e-4 3e-4 1e-3];

%% 7. 输出 --------------------------------------------------------------
C.OUT.root    = fullfile(fileparts(mfilename('fullpath')), '..', 'results');
C.OUT.fig     = fullfile(fileparts(mfilename('fullpath')), '..', 'figures');
C.PLOT.font   = '';          % 留空自动：Windows 宋体/微软雅黑；Mac 苹方
C.PLOT.visible = 'on';
end
