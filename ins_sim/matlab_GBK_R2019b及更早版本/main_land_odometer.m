function [res, S] = main_land_odometer(P)
% =====================================================================
%  程序 1：陆上 惯导/里程计 组合导航（15 维卡尔曼滤波，速度观测）
% =====================================================================
%  里程计误差模型（按任务要求）：
%     re(t)  = Ve·t                               真实东向位移（里程）
%     δre(t) = re(t)·0.01%                        里程误差
%     re~(t) = re(t) + δre(t)                     里程计输出带误差里程
%     Ve~(t) = [re~(t+Δt) - re~(t)]/Δt + Ne(t)    观测到的东向参考速度
%     Vn~(t) = Nn(t)                              观测到的北向参考速度
%  所有可调参数（误差项、天数等）见 config_params.m
%  用法：直接运行 main_land_odometer，或 P = config_params(); P.SIM.days = 10; main_land_odometer(P)
% =====================================================================
if nargin < 1, P = config_params(); end
c = P.LAND;
tr = traj_east(c.lat0_deg, c.lon0_deg, c.h0_m, c.ve_mps);
k  = c.odo_scale_pct/100;
sn = c.odo_noise_mps;
body = strcmp(c.obs_frame, 'body');

if ~body, r = [sn sn c.vu_noise_mps]; name = 'land_odometer'; ttl = '陆用 惯导/里程计';
else,     r = [c.nhc_noise_mps sn c.vu_noise_mps]; name = 'land_odometer_body'; ttl = '陆用 惯导/里程计（载体系观测）';
end
mask = [1 1 double(c.use_vu)];
outdir = fullfile(P.OUT.root, name);
meas_fn = @(t, Cnb) land_meas(t, tr, c, k, sn, body);
[res, S] = run_case(name, ttl, tr, meas_fn, double(body), r, mask, outdir, P);
plot_results(res, outdir, P);
end

function m = land_meas(t, tr, c, k, sn, body)
% 里程计观测生成（任务给定误差模型）
re_tilde = @(tt) tr.ve*tt*(1 + k);                       % re~ = re + δre
Ve = (re_tilde(t + c.odo_dt) - re_tilde(t))/c.odo_dt;     % 里程差分速度
n = randn(3, numel(t));
m = zeros(3, numel(t));
if ~body
    m(1,:) = Ve + sn*n(1,:);              % Ve~ = Δre~/Δt + Ne
    m(2,:) = sn*n(2,:);                   % Vn~ = Nn
    m(3,:) = c.vu_noise_mps*n(3,:);       % Vu~（天向约束）
else                                      % 载体系：x 侧向约束 / y 里程计 / z 天向约束
    m(1,:) = c.nhc_noise_mps*n(1,:);
    m(2,:) = Ve + sn*n(2,:);
    m(3,:) = c.vu_noise_mps*n(3,:);
end
end
