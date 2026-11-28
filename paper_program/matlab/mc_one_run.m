function out = mc_one_run(C, seed, spec, spec_true)
% 一次蒙特卡洛：完整非线性捷联解算 + 15 维闭环 KF，所有误差源按 1σ 随机抽样
%   spec      滤波器调谐用指标（默认 C.SPEC）
%   spec_true 真实误差抽样用指标（默认 = spec）
if nargin < 3 || isempty(spec), spec = C.SPEC; end
if nargin < 4 || isempty(spec_true), spec_true = spec; end
K = nav_const();  cs = C.CASE;  st = spec_true;
rng(seed);
nom = lincov_nominal(cs);
dt = cs.dt_imu;  T = cs.kf_period;
N = round(cs.days*86400/dt);  n_kf = round(T/dt);  n_save = round(cs.save_period/dt);
g = @(s, n) s*randn(n, 1);
% ---- IMU 误差抽样 ----
eps = g(st.gyro_bias*K.DPH, 3);
kg  = g(st.gyro_scale*1e-6, 3);
eg  = g(st.gyro_mis*K.ARCSEC, 6);                % xy xz yx yz zx zy
Kg  = diag(kg) + [0 eg(1) eg(2); eg(3) 0 eg(4); eg(5) eg(6) 0];
ab  = g(st.acc_bias*K.UG, 3);
ka  = g(st.acc_scale*1e-6, 3);
ea  = g(st.acc_mis*K.ARCSEC, 3);                 % xy xz yz
Ka  = diag(ka) + [0 ea(1) ea(2); 0 0 ea(3); 0 0 0];
w = (eye(3) + Kg)*nom.wb + eps;
f = (eye(3) + Ka)*nom.fb + ab;
wm = repmat(w*dt, 1, N);  vm = repmat(f*dt, 1, N);
if st.gyro_arw > 0, wm = wm + randn(3, N)*(st.gyro_arw*K.DPSH*sqrt(dt)); end
if st.acc_vrw  > 0, vm = vm + randn(3, N)*(st.acc_vrw*K.UG*sqrt(dt)); end
if st.gyro_rrw > 0                                % 陀螺零偏随机游走（零偏不稳定性）
    b = cumsum(randn(3, N), 2)*(st.gyro_rrw*K.DPH/60*sqrt(dt));
    wm = wm + b*dt;
end
% ---- 初始对准误差 ----
pr = g(st.att_level*K.ARCSEC, 2);
dh = g(st.att_heading*K.ARCSEC, 1);
q0 = a2qua(pr(1), pr(2), pi/2 + dh);
% ---- 测速观测（KF 周期内平均） ----
kv = g(st.vel_scale*1e-2, 1);
th = g(st.odo_mis*K.ARCSEC, 2);                  % 里程计安装偏角 θx, θz
n_obs = floor(N/n_kf);
sd = obs_noise_std(st.vel_noise, C.NHC_NOISE_MPS, cs.obs_frame, T);
meas = bsxfun(@times, randn(3, n_obs), sd(:));
if strcmp(cs.obs_frame, 'body'), v0 = nom.vb; else, v0 = nom.vn; end
meas = bsxfun(@plus, meas, v0*(1 + kv));
dmis = [th(2)*nom.v; 0; -th(1)*nom.v];           % 安装偏角引起的速度偏差（载体系）
if strcmp(cs.obs_frame, 'body'), meas = bsxfun(@plus, meas, dmis); else, meas = bsxfun(@plus, meas, nom.Cbn*dmis); end
% ---- 滤波器（与 LinCov 完全相同的调谐） ----
[Ft, Ht] = lincov_truth_model(nom, cs.obs_frame);
[~, ~, ~, Rf, P0f, qpsd] = lincov_filter_model(nom, Ft, Ht, spec, C.KF, T, cs.obs_frame, C.NHC_NOISE_MPS);
pos0 = [nom.L; nom.lon0; nom.h];
o = ins_kf_run(wm, vm, dt, n_kf, n_save, q0, nom.vn, pos0, meas, [1 1 1], ...
               double(strcmp(cs.obs_frame, 'body')), Rf, P0f, qpsd, true);
t = (1:size(o.att, 2))*n_save*dt;
lon_true = nom.lon0 + nom.v*t/(nom.RNh*cos(nom.L));
out.t  = t;
out.dE = (o.pos(2,:) - lon_true)*nom.RNh*cos(nom.L);    % 东向位置误差 [m]
out.dN = (o.pos(1,:) - nom.L)*nom.RMh;                  % 北向位置误差 [m]
out.dH = (o.att(3,:) - pi/2)/K.ARCSEC;                  % 航向误差 [″]
end
