function plot_compare(rs, outdir, fname, ttl, P)
% 多个方案综合位置误差对比
set_cjk_font(P);
if ~exist(outdir, 'dir'), mkdir(outdir); end
cols = [0.12 0.37 0.66; 0.75 0.22 0.17; 0.09 0.63 0.52; 0.56 0.27 0.68];
fig = figure('Visible', P.PLOT.visible, 'Position', [60 60 1000 460]); hold on; grid on;
lg = {}; ymax = P.NMI;
for i = 1:numel(rs)
    plot(rs{i}.t/86400, rs{i}.hor, 'Color', cols(i,:), 'LineWidth', 1.4);
    lg{end+1} = sprintf('%s（最大 %.0f m）', rs{i}.title, max(rs{i}.hor)); %#ok<AGROW>
    ymax = max(ymax, max(rs{i}.hor));
end
tmax = 0; for i = 1:numel(rs), tmax = max(tmax, rs{i}.t(end)/86400); end
plot([0 tmax], P.NMI*[1 1], 'k--', 'LineWidth', 1.3); lg{end+1} = '1 海里';
ylim([0 ymax*1.1]); xlabel('时间 (天)'); ylabel('综合位置误差 (m)');
legend(lg, 'Location', 'northwest'); title(ttl);
print(fig, fullfile(outdir, [fname '.png']), '-dpng', '-r150');
if strcmp(P.PLOT.visible, 'off'), close(fig); end
end
