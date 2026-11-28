% =====================================================================
%  第 1 步：名义指标下的 30 天误差预算（线性协方差分析）
% =====================================================================
clear; clc;
C = paper_config();  paper_style(C);
if ~exist(C.OUT.root, 'dir'), mkdir(C.OUT.root); end
D = C.TARGET.radius_m / C.TARGET.k_drms;          % DRMS 允许值

tic; res = lincov_run(C); t_lincov = toc;
fprintf('LinCov 用时 %.1f s\n', t_lincov);
tot = lincov_horiz(res);
[mx, im] = max(tot);
fprintf('30 天最大 DRMS = %.1f m，2DRMS = %.1f m（第 %.1f 天），判据 %.0f m\n', ...
        sqrt(mx), C.TARGET.k_drms*sqrt(mx), res.t(im)/86400, C.TARGET.radius_m);

% ---- 误差预算表 ----
info = C.SRC_INFO;
fid = fopen(fullfile(C.OUT.root, 'table_error_budget.csv'), 'w');
fprintf(fid, '误差源,名义值(1σ),单位,30天DRMS贡献/m,方差占比/%%\n');
fprintf('\n%-20s %12s %14s %10s\n', '误差源', '名义值', 'DRMS贡献/m', '占比/%');
budget = zeros(size(info, 1), 1);
for i = 1:size(info, 1)
    key = info{i,1};
    v = lincov_horiz(res, key);
    budget(i) = v(end);
    if isfield(C.SPEC, key), val = C.SPEC.(key); else, val = C.NHC_NOISE_MPS; end
    fprintf('%-20s %12.4g %14.2f %10.2f\n', info{i,2}, val, sqrt(v(end)), 100*v(end)/tot(end));
    fprintf(fid, '%s,%.6g,%s,%.3f,%.3f\n', info{i,2}, val, info{i,3}, sqrt(v(end)), 100*v(end)/tot(end));
end
fclose(fid);
save(fullfile(C.OUT.root, 'lincov_nominal.mat'), 'res', 'tot', 't_lincov', 'budget', '-v7');

% ---- 观测模型对比：导航系简化模型 ----
Cn = C;  Cn.CASE.obs_frame = 'nav';
res_nav = lincov_run(Cn);
tot_nav = lincov_horiz(res_nav);
save(fullfile(C.OUT.root, 'lincov_nav.mat'), 'res_nav', 'tot_nav', '-v7');
fprintf('导航系观测模型：30 天 2DRMS = %.1f m\n', C.TARGET.k_drms*sqrt(max(tot_nav)));

% ---- 图：各误差源 DRMS 贡献随时间 ----
d = res.t/86400;
fig = figure('Visible', C.PLOT.visible, 'Position', [100 100 640 400]);
semilogy(d, sqrt(tot), 'k', 'LineWidth', 2); hold on;
[~, ord] = sort(budget, 'descend');
lg = {'总 DRMS'};
for j = 1:6
    i = ord(j);
    semilogy(d, sqrt(lincov_horiz(res, info{i,1})));
    lg{end+1} = info{i,2}; %#ok<SAGROW>
end
plot([0 d(end)], D*[1 1], 'r--');  lg{end+1} = '允许 DRMS（2DRMS = 1 n mile）';
xlabel('时间/d'); ylabel('水平位置误差 DRMS/m'); grid on; xlim([0 d(end)]);
legend(lg, 'Location', 'southeast');
save_paper_fig(fig, C, 'fig1_error_budget');
