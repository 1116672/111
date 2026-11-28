% =====================================================================
%  第 2 步：蒙特卡洛验证线性协方差分析
% =====================================================================
clear; clc;
C = paper_config();  paper_style(C);
S = load(fullfile(C.OUT.root, 'lincov_nominal.mat'));       % 先运行 step1
mc = mc_run(C, [], 'mc_nominal');
drms_mc = sqrt(mean(mc.dE.^2 + mc.dN.^2, 1));
drms_lc = sqrt(S.tot(:)');
n = min(numel(drms_mc), numel(drms_lc));
ratio = drms_mc(1:n)./drms_lc(1:n);
fprintf('蒙特卡洛/LinCov DRMS 比值：30 天末 %.3f，全程 %.3f ~ %.3f\n', ratio(end), min(ratio(24:end)), max(ratio(24:end)));
fprintf('计算用时：LinCov %.1f s，蒙特卡洛 %d 次 %.0f s\n', S.t_lincov, size(mc.dE, 1), mc.elapsed);
% 95% 置信区间（χ² 分布，自由度 2N）
N = size(mc.dE, 1);
lo = sqrt(2*N/chi2inv_approx(0.975, 2*N));  hi = sqrt(2*N/chi2inv_approx(0.025, 2*N));
fprintf('%d 次样本的 DRMS 95%% 置信区间：[%.3f, %.3f] × 真值\n', N, lo, hi);
save(fullfile(C.OUT.root, 'mc_validation.mat'), 'drms_mc', 'drms_lc', 'ratio', 'lo', 'hi', '-v7');

d = mc.t/86400;
fig = figure('Visible', C.PLOT.visible, 'Position', [100 100 640 400]);
hor = sqrt(mc.dE.^2 + mc.dN.^2);
h1 = plot(d, hor', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5); hold on;
h2 = plot(d, drms_mc, 'b', 'LineWidth', 2);
h3 = plot(S.res.t/86400, drms_lc, 'r--', 'LineWidth', 2);
h4 = plot(S.res.t/86400, [lo; hi]*drms_lc, 'r:', 'LineWidth', 1);
xlabel('时间/d'); ylabel('水平位置误差/m'); grid on; xlim([0 d(end)]);
legend([h1(1) h2 h3 h4(1)], {'单次蒙特卡洛', '蒙特卡洛 DRMS', '线性协方差 DRMS', '95% 置信区间'}, 'Location', 'northwest');
save_paper_fig(fig, C, 'fig2_mc_validation');
