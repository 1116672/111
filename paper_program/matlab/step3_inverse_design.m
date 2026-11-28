% =====================================================================
%  第 3 步：器件精度指标反推
%   (a) 固定增益单位灵敏度 -> 单项容许上限（解析，免重复仿真）
%   (b) 匹配调谐单项扫描   -> 单项容许上限（滤波器按新指标重新调谐）
%   (c) 惯组等级 × 里程计刻度系数 可行域
% =====================================================================
clear; clc;
C = paper_config();  paper_style(C);
S = load(fullfile(C.OUT.root, 'lincov_nominal.mat'));        % 先运行 step1
res = S.res;  tot = S.tot;
R = C.TARGET.radius_m;  k = C.TARGET.k_drms;  D2 = (R/k)^2;
info = C.SRC_INFO;

%% (a) 固定增益单位灵敏度与单项容许上限 -------------------------------
fprintf('\n(a) 固定增益单项容许上限（其余指标保持名义值）\n');
fid = fopen(fullfile(C.OUT.root, 'table_allowable_fixed_gain.csv'), 'w');
fprintf(fid, '误差源,单位,名义值,单位灵敏度系数(30天)/(m^2/单位^2),容许上限\n');
allow_fixed = struct();
for i = 1:size(info, 1)
    key = info{i,1};
    if ~isfield(C.SPEC, key), continue; end
    vi = lincov_horiz(res, key);
    ci = lincov_horiz_c(res, key);                    % 单位灵敏度系数 c_i(t)
    other = tot - vi;
    ok = ci > 0;
    smax = min(sqrt(max(D2 - other(ok), 0)./ci(ok)));
    allow_fixed.(key) = smax;
    if C.SPEC.(key) > 0, rt = sprintf('（为名义值的 %.1f 倍）', smax/C.SPEC.(key)); else, rt = ''; end
    fprintf('%-20s 名义 %10.4g %-7s 容许上限 %12.4g%s\n', info{i,2}, C.SPEC.(key), info{i,3}, smax, rt);
    fprintf(fid, '%s,%s,%.6g,%.6g,%.6g\n', info{i,2}, info{i,3}, C.SPEC.(key), ci(end), smax);
end
fclose(fid);

%% (b) 匹配调谐单项扫描 -------------------------------------------------
fprintf('\n(b) 匹配调谐单项扫描\n');
keys = fieldnames(C.SWEEP.single);
sweep = struct();
for j = 1:numel(keys)
    key = keys{j};  lv = C.SWEEP.single.(key);
    m2 = zeros(size(lv));
    for q = 1:numel(lv)
        sp = C.SPEC;  sp.(key) = lv(q);
        r2 = lincov_run(C, sp);
        m2(q) = k*sqrt(max(lincov_horiz(r2)));
        fprintf('  %-12s = %10.4g  -> 30 天最大 2DRMS %9.1f m\n', key, lv(q), m2(q));
    end
    sweep.(key).levels = lv;  sweep.(key).max2drms = m2;
    sweep.(key).allow  = interp_allow(lv, m2, R);
    sweep.(key).allow_fixed = allow_fixed.(key);
    fprintf('  => 匹配调谐容许上限 %.4g（固定增益估计 %.4g）\n', sweep.(key).allow, allow_fixed.(key));
end

%% (c) 惯组等级 × 里程计刻度系数可行域 ---------------------------------
fprintf('\n(c) 惯组等级扫描\n');
gg = C.SWEEP.gyro_bias_grid;
ks = logspace(-4, -1, 61);                    % 里程计刻度系数 1σ [%]
G = zeros(numel(gg), numel(ks));
kmax = zeros(size(gg));  base2 = zeros(size(gg));
for q = 1:numel(gg)
    sp = C.SPEC;
    sp.gyro_bias = gg(q);
    sp.acc_bias  = gg(q)*C.SWEEP.acc_per_gyro;
    sp.gyro_arw  = gg(q)*C.SWEEP.arw_per_gyro;
    r2 = lincov_run(C, sp);
    vt = lincov_horiz(r2);
    vs = lincov_horiz(r2, 'vel_scale');
    cs = lincov_horiz_c(r2, 'vel_scale');     % 刻度系数单位灵敏度
    other = vt - vs;
    for p = 1:numel(ks), G(q,p) = k*sqrt(max(other + cs*ks(p)^2)); end
    kmax(q) = min(sqrt(max(D2 - other, 0)./cs));
    base2(q) = k*sqrt(max(other));            % 无刻度误差时的 2DRMS
    fprintf('  陀螺零偏 %6.3f °/h（加表 %6.1f μg）: 不含刻度误差 2DRMS %8.1f m，容许里程计刻度系数 %.4f %%\n', ...
            gg(q), sp.acc_bias, base2(q), kmax(q));
end
%% (d) 里程计安装偏角容许值与滤波器调谐的耦合 ------------------------
fprintf('\n(d) 安装偏角容许值 vs 滤波器陀螺零偏随机游走调谐\n');
tq = C.SWEEP.mis_vs_tune;
mis_allow = zeros(size(tq));  mis_head = zeros(size(tq));
for q = 1:numel(tq)
    Ck = C;  Ck.KF.gyro_bias_rw_dph_rth = tq(q);     % 只改滤波器假设，真实零偏仍为常值
    r2 = lincov_run(Ck, C.SPEC);
    vt = lincov_horiz(r2);
    cm = lincov_horiz_c(r2, 'odo_mis');
    mis_allow(q) = min(sqrt(max(D2 - vt, 0)./max(cm, eps)));
    mis_head(q)  = sqrt(r2.c.odo_mis(end, 3))*20/(pi/180/3600);   % 20″ 安装偏角引起的航向误差 [″]
    fprintf('  滤波器零偏随机游走 %.0e °/h/√h：容许安装偏角 %.1f″，20″ 偏角引起航向误差 %.1f″\n', ...
            tq(q), mis_allow(q), mis_head(q));
end

save(fullfile(C.OUT.root, 'inverse_design.mat'), 'allow_fixed', 'sweep', 'gg', 'ks', 'G', 'kmax', 'base2', 'tq', 'mis_allow', 'mis_head', '-v7');
fid = fopen(fullfile(C.OUT.root, 'table_grade_vs_odometer.csv'), 'w');
fprintf(fid, '陀螺零偏(1σ)/(°/h),加表零偏(1σ)/μg,不含刻度误差2DRMS/m,容许里程计刻度系数(1σ)/%%\n');
for q = 1:numel(gg)
    fprintf(fid, '%.4g,%.4g,%.2f,%.5f\n', gg(q), gg(q)*C.SWEEP.acc_per_gyro, base2(q), kmax(q));
end
fclose(fid);

%% 图 3：单项扫描 --------------------------------------------------------
fig = figure('Visible', C.PLOT.visible, 'Position', [100 100 760 760]);
tt = struct('gyro_bias', '(a) 陀螺零偏', 'acc_bias', '(b) 加速度计零偏', ...
            'att_heading', '(c) 初始航向对准误差', 'gyro_arw', '(d) 陀螺角随机游走', ...
            'gyro_rrw', '(e) 陀螺零偏随机游走', 'odo_mis', '(f) 里程计安装偏角');
xl = struct('gyro_bias', '陀螺零偏/(°·h^{-1})', 'acc_bias', '加速度计零偏/μg', ...
            'att_heading', '航向对准误差/(″)', 'gyro_arw', '角随机游走/(°·h^{-1/2})', ...
            'gyro_rrw', '零偏随机游走/(°·h^{-3/2})', 'odo_mis', '安装偏角/(″)');
for j = 1:numel(keys)
    subplot(3, 2, j);
    key = keys{j};
    loglog(sweep.(key).levels, sweep.(key).max2drms, 'bo-'); hold on; grid on;
    xx = sweep.(key).levels([1 end]);
    plot(xx, R*[1 1], 'r--');
    if C.SPEC.(key) > 0
        plot(C.SPEC.(key), interp1(log(sweep.(key).levels), sweep.(key).max2drms, ...
             log(C.SPEC.(key)), 'linear', 'extrap'), 'ks', 'MarkerFaceColor', 'k');
    end
    xlabel(xl.(key)); ylabel('30 d 最大 2DRMS/m'); title(tt.(key), 'FontWeight', 'normal');
end
save_paper_fig(fig, C, 'fig3_single_sweep');

%% 图 4：可行域（陀螺零偏随机游走 × 里程计刻度系数，滤波器匹配调谐） ------
fprintf('\n(e) 可行域：陀螺零偏随机游走 × 里程计刻度系数\n');
rg = C.SWEEP.rrw_grid;
G2 = zeros(numel(rg), numel(ks));  kmax_rrw = zeros(size(rg));
for q = 1:numel(rg)
    sp = C.SPEC;  sp.gyro_rrw = rg(q);
    r2 = lincov_run(C, sp);
    vt = lincov_horiz(r2);  vs = lincov_horiz(r2, 'vel_scale');
    cs = lincov_horiz_c(r2, 'vel_scale');  other = vt - vs;
    for p = 1:numel(ks), G2(q,p) = k*sqrt(max(other + cs*ks(p)^2)); end
    kmax_rrw(q) = min(sqrt(max(D2 - other, 0)./cs));
    fprintf('  零偏随机游走 %.2e °/h/√h：容许里程计刻度系数 %.5f %%\n', rg(q), kmax_rrw(q));
end
save(fullfile(C.OUT.root, 'feasible_region.mat'), 'rg', 'ks', 'G2', 'kmax_rrw', '-v7');
fig = figure('Visible', C.PLOT.visible, 'Position', [100 100 640 440]);
[KK, RR] = meshgrid(ks, rg);
contourf(log10(KK), log10(RR), G2/R, [0 0.25 0.5 1 2 4 8 16 32]); hold on;
contour(log10(KK), log10(RR), G2/R, [1 1], 'r', 'LineWidth', 2.5);
plot(log10(C.SPEC.vel_scale), log10(rg(1)), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
colormap(flipud(gray)*0.6 + 0.4);
xlabel('里程计刻度系数误差 lg(σ/%)'); ylabel('陀螺零偏随机游走 lg(σ/(°·h^{-3/2}))');
cb = colorbar; ylabel(cb, '30 d 最大 2DRMS / 1 n mile');
save_paper_fig(fig, C, 'fig4_feasible_region');
