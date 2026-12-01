function out = main_underwater(mode, P)
% =====================================================================
%  程序 2：水下 惯导/测速 组合导航（15 维卡尔曼滤波，速度观测）
% =====================================================================
%  mode = 'prop' : 螺旋桨转速测进速(0.1 m/s) + 洋流速度(0.05 m/s)，两个噪声叠加
%                  Ve~ = Ve + Nprop,e + Ncur,e ;  Vn~ = Nprop,n + Ncur,n
%  mode = 'dvl'  : DVL 测速，噪声 0.02 m/s
%                  P.DVLWIN.enable = true 时只在每天指定时段有 DVL 观测（见 config_params 5b 节），
%                  深度/天向观测全程保留，仿真天数取 P.DVLWIN.days
%  mode = 'both' : 两种方案都跑并画对比图（默认）
%  所有可调参数见 config_params.m
%  用法：main_underwater  或  main_underwater('dvl')  或  main_underwater('both', P)
% =====================================================================
if nargin < 1 || isempty(mode), mode = 'both'; end
if nargin < 2, P = config_params(); end
if strcmp(mode, 'both'), modes = {'prop', 'dvl'}; else, modes = {mode}; end
out = {};
for i = 1:numel(modes)
    [res, S] = run_one(modes{i}, P);
    out{end+1} = struct('res', res, 'S', S); %#ok<AGROW>
end
if numel(out) == 2
    sfx = ''; if strcmp(P.UW.obs_frame, 'body'), sfx = '_body'; end
    plot_compare({out{1}.res, out{2}.res}, fullfile(P.OUT.root, ['underwater_compare' sfx]), ...
                 'compare_horizontal_error', '水下两种组合方案综合位置误差对比', P);
end
end

function [res, S] = run_one(mode, P)
c = P.UW;
tr = traj_east(c.lat0_deg, c.lon0_deg, c.h0_m, c.ve_mps);
body = strcmp(c.obs_frame, 'body');
ax = 1 + body;                                   % 东向(nav) 或 前向(body) 分量
dt = P.SIM.kf_period;
if strcmp(mode, 'prop')
    s = hypot(c.prop_noise_mps, c.current_noise_mps); ttl = '水下 惯导/水速计(螺旋桨+洋流)';
else
    s = c.dvl_noise_mps; ttl = '水下 惯导/DVL';
end
sfx = ''; if body, sfx = '_body'; ttl = [ttl '（载体系观测）']; end
name = ['underwater_' mode sfx];
win = [];
if strcmp(mode, 'dvl') && isfield(P, 'DVLWIN') && P.DVLWIN.enable
    P.SIM.days = P.DVLWIN.days;
    win = dvl_window(P);
    name = [name '_window'];
    ttl  = [ttl '（间歇 DVL：' dvl_window_text(win) '）'];
end
outdir = fullfile(P.OUT.root, name);
meas_fn = @(t, Cnb) uw_meas(t, tr, c, mode, ax, dt);
[res, S] = run_case(name, ttl, tr, meas_fn, double(body), [s s c.vu_noise_mps], ...
                    [1 1 double(c.use_vu)], outdir, P, win);
plot_results(res, outdir, P);
end

function m = uw_meas(t, tr, c, mode, ax, dt)
% 水速计 / DVL 观测生成（任务给定误差模型）
n = numel(t);
m = zeros(3, n);
if strcmp(mode, 'prop')                  % 螺旋桨进速噪声 + 洋流速度噪声 叠加
    m(ax,:) = tr.ve;
    m = m + colored_noise(n, c.prop_noise_mps, c.prop_tau_s, dt) ...
          + colored_noise(n, c.current_noise_mps, c.current_tau_s, dt);
else                                     % DVL
    m(ax,:) = tr.ve*(1 + c.dvl_scale_pct/100);
    m = m + colored_noise(n, c.dvl_noise_mps, c.dvl_tau_s, dt);
end
m(3,:) = c.vu_noise_mps*randn(1, n);     % 深度计 / 天向速度辅助
end
