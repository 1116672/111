function P = config_params()
% =====================================================================
%  组合导航仿真 —— 可调参数总表（所有误差模型与运行天数都在这里改）
% =====================================================================
%  * 惯组误差项按任务表格给出，表格标注为 3σ 值：
%      P.IMU.mode = '3sigma' : 直接把表中 3σ 数值作为真实误差注入（保守/最恶劣，可复现）
%      P.IMU.mode = 'random' : 按 σ = 表值/3 高斯随机抽样（P.SIM.seed 控制）
%    想改变某一项的符号，直接填负数即可。
%  * 坐标系：导航系 n = 东-北-天 (ENU)；载体系 b = 右-前-上。
%  * 航向角：北偏东为正，正东 = 90°。
%  * 单位写在字段名里，改参数时请保持单位。
% =====================================================================

%% 1. 仿真总体设置 ------------------------------------------------------
P.SIM.days        = 30;      % 仿真天数（任务要求 30 天）
P.SIM.dt_imu      = 1.0;     % 惯导解算 / IMU 采样周期 [s]
P.SIM.kf_period   = 1.0;     % 卡尔曼滤波周期 = 速度观测周期 [s]（须为 dt_imu 整数倍）
P.SIM.save_period = 60.0;    % 结果保存间隔 [s]（只影响画图分辨率）
P.SIM.seed        = 2026;    % 随机数种子

P.NMI = 1852.0;              % 1 海里 [m]，综合位置误差判据

%% 2. 惯组 (IMU) 误差项 —— 对应表格“惯组工具误差项 (3σ)” ------------------
P.IMU.mode = '3sigma';                        % '3sigma' 或 'random'
P.IMU.gyro_bias_dph   = [0.006 0.006 0.006];  % 陀螺零次项漂移 sD0x/y/z      [°/h]
% 陀螺安装误差 sE_yx..sE_zy [″]；约定 E_ij：j 轴角速度耦合进 i 轴陀螺
P.IMU.gyro_install_arcsec = struct('yx',6,'xy',6,'zx',6,'xz',6,'yz',6,'zy',6);
P.IMU.gyro_arw_dpsh   = [4e-5 4e-5 4e-5];     % 陀螺随机游走 Rcx1/y1/z1      [°/√h]
P.IMU.gyro_scale_ppm  = [3 3 3];              % 陀螺标度因数 sKbx1/y1/z1     [ppm]
P.IMU.acc_bias_ug     = [10 10 10];           % 加表零次项偏移 sK0x/y/z      [ug]
% 加表安装误差 wE_xy, wE_xz, wE_yz [″]；约定 x 轴为基准
P.IMU.acc_install_arcsec  = struct('xy',6,'xz',6,'yz',6);
P.IMU.acc_scale_ppm   = [10 10 10];           % 加表标度因数 sKwx1/y1/z1     [ppm]
P.IMU.acc_vrw_ug_rtHz = [0 0 0];              % 加表速度随机游走（表中未给，默认 0）[ug/√Hz]

%% 3. 初始对准误差 —— 对应表格“初始对准误差” ------------------------------
P.INIT.heading_arcsec = 20;     % 航向 20″
P.INIT.pitch_arcsec   = 3;      % 俯仰 3″
P.INIT.roll_arcsec    = 3;      % 横滚 3″
P.INIT.vel_mps        = [0 0 0];% 初始速度误差 E/N/U [m/s]
P.INIT.pos_m          = [0 0 0];% 初始位置误差 E/N/U [m]

%% 4. 陆用：里程计组合（程序 1：main_land_odometer.m） ----------------------
P.LAND.lat0_deg = 34;  P.LAND.lon0_deg = 108;  P.LAND.h0_m = 400;   % 起点
P.LAND.ve_mps        = 4.0;     % 东向速度 Ve = 4 m/s（约 15 km/h）
P.LAND.odo_scale_pct = 0.01;    % 里程计误差 0.01%：δre(t) = re(t)*0.01%
P.LAND.odo_noise_mps = 0.02;    % 里程计速度噪声标准差 0.02 m/s（Ne, Nn）
P.LAND.odo_dt        = 1.0;     % 里程差分间隔 Δt [s]
P.LAND.obs_frame     = 'nav';   % 'nav'：按任务模型在导航系观测 Ve~, Vn~（默认）
                                % 'body'：里程计测前向速度 + 侧向/天向约束（扩展分析）
P.LAND.use_vu        = true;    % 是否观测天向速度（抑制高度通道发散）
P.LAND.vu_noise_mps  = 0.02;    % 天向速度观测噪声 [m/s]
P.LAND.nhc_noise_mps = 0.02;    % body 模式侧向约束噪声 [m/s]

%% 5. 水下：水速计 / DVL 组合（程序 2：main_underwater.m） -----------------
P.UW.lat0_deg = 20;  P.UW.lon0_deg = 130;  P.UW.h0_m = -100;       % 起点（深 100 m）
P.UW.ve_mps            = 4.0;   % 东向速度 Ve = 4 m/s（约 8 节）
% 方案(1)：螺旋桨转速测进速 + 洋流速度，两个噪声叠加
P.UW.prop_noise_mps    = 0.10;  % 螺旋桨转速测进速精度 0.1 m/s
P.UW.current_noise_mps = 0.05;  % 洋流速度精度 0.05 m/s
P.UW.prop_tau_s        = 0;     % 噪声相关时间 [s]：0 = 白噪声；>0 = 一阶马尔可夫
P.UW.current_tau_s     = 0;
% 方案(2)：DVL 测速
P.UW.dvl_noise_mps     = 0.02;  % DVL 测速噪声 0.02 m/s
P.UW.dvl_tau_s         = 0;
P.UW.dvl_scale_pct     = 0;     % DVL 刻度误差（任务未给，默认 0）
P.UW.obs_frame         = 'nav';
P.UW.use_vu            = true;  % 深度计 / 天向速度辅助
P.UW.vu_noise_mps      = 0.02;

%% 5b. DVL 间歇观测（只对 DVL 方案生效；深度/天向速度观测全程保留） --------
P.DVLWIN.enable  = true;     % true：只在下面的时段有 DVL 观测；false：全时段有 DVL
P.DVLWIN.windows = [0 2];    % ★ 每天有 DVL 的时段，每行一段：[开始时刻/h  持续时长/h]
                             %   [0 2]        -> 每天 00:00~02:00（默认）
                             %   [8 2]        -> 每天 08:00~10:00
                             %   [0 2; 12 2]  -> 每天 00:00~02:00 和 12:00~14:00 两段
                             %   [23 2]       -> 每天 23:00~次日 01:00（可跨零点）
                             %   [0 0.5]      -> 每天 00:00~00:30（时长可为小数）
P.DVLWIN.days    = 90;       % 间歇观测时的仿真天数（DVL 方案运行时覆盖 P.SIM.days）
P.DVLWIN.no_pos_update = false;  % true：速度量测更新时不修正水平位置（位置作为“考虑状态”，Schmidt 滤波），
                                 %       防止长时间无 DVL 后滤波器借位置-速度相关性误修正位置

%% 6. 卡尔曼滤波调参（一般不用动） ----------------------------------------
P.KF.p0_att_arcsec    = [3 3 20];          % φE, φN, φU
P.KF.p0_vel_mps       = [0.05 0.05 0.05];
P.KF.p0_pos_m         = [5 5 5];           % E/N/U
P.KF.p0_acc_bias_ug   = [40 40 40];   % 含加表安装误差引起的等效零偏 (6″·g≈29ug)
P.KF.p0_gyro_bias_dph = [0.006 0.006 0.006];
P.KF.q_gyro_arw_dpsh        = 4e-5;        % 过程噪声下限（为未建模误差留余量）
P.KF.q_acc_vrw_ug_rtHz      = 2.0;
P.KF.q_gyro_bias_rw_dph_rth = 1e-5;        % 陀螺零偏随机游走 [°/h/√h]
P.KF.q_acc_bias_rw_ug_rth   = 0.05;        % 加表零偏随机游走 [ug/√h]

%% 7. 画图 / 输出 ----------------------------------------------------------
P.PLOT.font    = '';           % 中文字体，如 'SimHei'；留空则自动：Windows 微软雅黑 / Mac 苹方
P.PLOT.visible = 'on';         % 'off' 则只存图不弹窗
P.OUT.root     = fullfile(fileparts(mfilename('fullpath')), 'results');   % 输出目录
end
