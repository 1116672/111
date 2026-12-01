function [res, S] = run_case(name, title_str, tr, meas_fn, obs_frame, r_std, mask, outdir, P, win)
% 运行一次组合导航：生成带误差 IMU 与观测 -> INS/KF -> 误差统计 -> 存盘
%   meas_fn(t_obs, Cnb_true) 返回 3×n_obs 参考速度（nav 或 body 系）
%   win（可选）：DVL 观测时段（dvl_window 生成），缺省 = 全时段有观测
if nargin < 10, win = []; end
K = nav_const();
if ~exist(outdir, 'dir'), mkdir(outdir); end
dt     = P.SIM.dt_imu;
N      = round(P.SIM.days*86400/dt);
n_kf   = round(P.SIM.kf_period/dt);
n_save = round(P.SIM.save_period/dt);
rng(P.SIM.seed);

% ---------- IMU：真值 + 零偏 + 标度/安装误差 + 随机游走 ----------
imu = imu_error_params(P);
w = (eye(3) + imu.Kg)*tr.wb + imu.eps;
f = (eye(3) + imu.Ka)*tr.fb + imu.acc_bias;
wm = repmat(w*dt, 1, N);
vm = repmat(f*dt, 1, N);
if any(imu.arw > 0), wm = wm + bsxfun(@times, randn(3, N), imu.arw*sqrt(dt)); end
if any(imu.vrw > 0), vm = vm + bsxfun(@times, randn(3, N), imu.vrw*sqrt(dt)); end
eq.gyro = w - tr.wb;  eq.acc = f - tr.fb;       % 等效零偏（含安装/标度误差投影）

% ---------- 速度观测 ----------
n_obs = floor(N/n_kf);
t_obs = (1:n_obs)*n_kf*dt;
meas  = meas_fn(t_obs, tr.Cbn');

% ---------- 初始状态 = 真值 + 初始对准误差 ----------
ie = P.INIT;
q0  = a2qua(tr.att(1) + ie.pitch_arcsec*K.ARCSEC, tr.att(2) + ie.roll_arcsec*K.ARCSEC, ...
            tr.att(3) + ie.heading_arcsec*K.ARCSEC);
vn0 = tr.vn + ie.vel_mps(:);
dp  = ie.pos_m(:);
pos0 = traj_pos(tr, 0) + [dp(2)/tr.RMh; dp(1)/(tr.RNh*cos(tr.L)); dp(3)];

% ---------- 滤波参数 ----------
k = P.KF;
P0 = [k.p0_att_arcsec(:)*K.ARCSEC; k.p0_vel_mps(:);
      k.p0_pos_m(2)/tr.RMh; k.p0_pos_m(1)/(tr.RNh*cos(tr.L)); k.p0_pos_m(3);
      k.p0_acc_bias_ug(:)*K.UG; k.p0_gyro_bias_dph(:)*K.DPH].^2;
qg = max(k.q_gyro_arw_dpsh*K.DPSH, max(imu.arw))^2;
qa = max(k.q_acc_vrw_ug_rtHz*K.UG, max(imu.vrw))^2;
qpsd = [qg qg qg, qa qa qa, ...
        repmat((k.q_acc_bias_rw_ug_rth*K.UG/60)^2, 1, 3), ...
        repmat((k.q_gyro_bias_rw_dph_rth*K.DPH/60)^2, 1, 3)];
r_obs = r_std(:)'.^2;

fprintf('[%s] 开始解算：%g 天，%d 个 IMU 周期 ...\n', name, P.SIM.days, N);
tic;
o = ins_kf_run(wm, vm, dt, n_kf, n_save, q0, vn0, pos0, meas, mask, obs_frame, ...
               r_obs, P0, qpsd, true, win);
cpu = toc;
clear wm vm meas

% ---------- 误差 ----------
t = (1:size(o.att,2))*n_save*dt;
pt = traj_pos(tr, t);
err.att = bsxfun(@minus, o.att, tr.att)/K.ARCSEC;                % 角秒
err.att(3,:) = mod(err.att(3,:) + 648000, 1296000) - 648000;
err.vel = bsxfun(@minus, o.vn, tr.vn);                           % m/s
err.pos = [(o.pos(2,:) - pt(2,:))*tr.RNh*cos(tr.L);              % 东 [m]
           (o.pos(1,:) - pt(1,:))*tr.RMh;                         % 北 [m]
            o.pos(3,:) - pt(3,:)];                                 % 天 [m]
hor = sqrt(err.pos(1,:).^2 + err.pos(2,:).^2);

res = struct('name', name, 'title', title_str, 't', t, 'att', o.att, 'vn', o.vn, ...
             'pos', o.pos, 'ptrue', pt, 'bias', o.bias, 'std', o.std, 'err', err, ...
             'hor', hor, 'eq', eq, 'imu', imu, 'tr', tr, 'cpu', cpu, 'NMI', P.NMI);
res.win = win;
S = summarize_result(res, P);
save_result(res, S, outdir, P);
if S.within_1nmi, verdict = '未超过'; else, verdict = '超过'; end
fprintf('[%s] 完成：用时 %.1f s，最大综合位置误差 %.1f m (%.3f n mile)，%s 1 海里\n', ...
        name, cpu, S.max_hor_err_m, S.max_hor_err_nmi, verdict);
end
