function plot_results(r, outdir, P)
% 画图：1 姿态 2 速度 3 位置 4 综合位置误差(1 海里判据) 5 零偏估计 6 航迹
K = nav_const();
set_cjk_font(P);
d = r.t/86400;  e = r.err;  sd = r.std;  tr = r.tr;
cNav = [0.12 0.37 0.66]; cErr = [0.75 0.22 0.17]; cSig = [0.5 0.55 0.55]; cRef = [0.90 0.49 0.13];
vis = P.PLOT.visible;

%% 1 姿态
fig = figure('Visible', vis, 'Position', [60 60 1100 720]);
nm = {'俯仰角', '横滚角', '航向角'};
sg = sd(1:3,:)/K.ARCSEC;
for i = 1:3
    subplot(3,2,2*i-1); plot(d, r.att(i,:)/K.DEG, 'Color', cNav); grid on;
    ylabel([nm{i} ' (°)']);
    subplot(3,2,2*i); plot(d, e.att(i,:), 'Color', cErr); hold on; grid on;
    plot(d, 3*sg(i,:), '--', 'Color', cSig); plot(d, -3*sg(i,:), '--', 'Color', cSig);
    ylabel([nm{i} '误差 (″)']);
end
subplot(3,2,1); title([r.title ' — 导航解算姿态']);
subplot(3,2,2); title('姿态误差（解算-真值），虚线 ±3σ'); legend('误差', '±3σ');
subplot(3,2,5); xlabel('时间 (天)'); subplot(3,2,6); xlabel('时间 (天)');
save_fig(fig, outdir, '1_attitude');

%% 2 速度
fig = figure('Visible', vis, 'Position', [60 60 1100 720]);
nm = {'东向速度', '北向速度', '天向速度'};
for i = 1:3
    subplot(3,2,2*i-1); plot(d, r.vn(i,:), 'Color', cNav); hold on; grid on;
    plot([d(1) d(end)], tr.vn(i)*[1 1], ':', 'Color', cRef, 'LineWidth', 1.2);
    ylabel([nm{i} ' (m/s)']);
    subplot(3,2,2*i); plot(d, e.vel(i,:), 'Color', cErr); hold on; grid on;
    plot(d, 3*sd(3+i,:), '--', 'Color', cSig); plot(d, -3*sd(3+i,:), '--', 'Color', cSig);
    ylabel([nm{i} '误差 (m/s)']);
end
subplot(3,2,1); title([r.title ' — 导航解算速度']); legend('解算', '真值');
subplot(3,2,2); title('速度误差（解算-真值），虚线 ±3σ');
subplot(3,2,5); xlabel('时间 (天)'); subplot(3,2,6); xlabel('时间 (天)');
save_fig(fig, outdir, '2_velocity');

%% 3 位置
fig = figure('Visible', vis, 'Position', [60 60 1100 720]);
subplot(3,2,1); plot(d, r.pos(1,:)/K.DEG, 'Color', cNav); grid on; ylabel('纬度 (°)');
title([r.title ' — 导航解算位置']);
subplot(3,2,3); plot(d, r.pos(2,:)/K.DEG, 'Color', cNav); hold on; grid on;
plot(d, r.ptrue(2,:)/K.DEG, ':', 'Color', cRef, 'LineWidth', 1.2);
ylabel('经度 (°，未折算)'); legend('解算', '真值', 'Location', 'northwest');
subplot(3,2,5); plot(d, r.pos(3,:), 'Color', cNav); grid on; ylabel('高度 (m)'); xlabel('时间 (天)');
sE = sd(8,:)*tr.RNh*cos(tr.L);  sN = sd(7,:)*tr.RMh;  sU = sd(9,:);
ss = {sE, sN, sU};  nm = {'东向位置误差', '北向位置误差', '天向位置误差'};
for i = 1:3
    subplot(3,2,2*i); plot(d, e.pos(i,:), 'Color', cErr); hold on; grid on;
    plot(d, 3*ss{i}, '--', 'Color', cSig); plot(d, -3*ss{i}, '--', 'Color', cSig);
    ylabel([nm{i} ' (m)']);
end
subplot(3,2,2); title('位置误差（解算-真值），虚线 ±3σ'); subplot(3,2,6); xlabel('时间 (天)');
save_fig(fig, outdir, '3_position');

%% 4 综合位置误差 vs 1 海里
fig = figure('Visible', vis, 'Position', [60 60 1000 460]);
hor = r.hor;  [mx, i] = max(hor);
plot(d, hor, 'Color', cErr, 'LineWidth', 1.5); hold on; grid on;
plot([0 d(end)], P.NMI*[1 1], 'k--', 'LineWidth', 1.3);
plot(d(i), mx, 'o', 'Color', cErr, 'MarkerFaceColor', cErr);
ylim([0 max(mx, P.NMI)*1.1]); xlim([0 d(end)]);
xlabel('时间 (天)'); ylabel('综合位置误差 √(δE^2+δN^2)  (m)');
if mx <= P.NMI
    vt = sprintf('结论：%g 天内综合位置误差未超过 1 海里', P.SIM.days); vc = [0.12 0.49 0.2];
else
    vt = sprintf('结论：综合位置误差超过 1 海里（第 %.1f 天起）', d(find(hor > P.NMI, 1))); vc = [0.72 0.11 0.11];
end
text(d(end)*0.02, max(mx, P.NMI)*1.03, vt, 'Color', vc, 'FontWeight', 'bold', 'FontSize', 11);
text(d(i), mx, sprintf('  最大 %.0f m (%.3f n mile)', mx, mx/P.NMI), ...
     'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
legend('综合位置误差', sprintf('1 海里 = %.0f m', P.NMI), 'Location', 'southeast');
title([r.title ' — 综合位置误差与 1 海里判据']);
if isfield(r, 'win') && ~isempty(r.win)
    shade_dvl(gca, r.win, d(end));
    text(d(end)*0.02, max(mx, P.NMI)*0.95, '绿色竖条：有 DVL 观测的时段', 'FontSize', 9, 'Color', [0.1 0.5 0.2]);
end
save_fig(fig, outdir, '4_horizontal_error_1nmi');

%% 5 零偏估计
fig = figure('Visible', vis, 'Position', [60 60 1100 560]);
ax = 'xyz';
for i = 1:3
    subplot(2,3,i); plot(d, r.bias(i,:)/K.UG, 'Color', cNav); hold on; grid on;
    plot([0 d(end)], r.imu.acc_bias(i)/K.UG*[1 1], '--', 'Color', cRef);
    plot([0 d(end)], r.eq.acc(i)/K.UG*[1 1], ':', 'Color', [0.09 0.63 0.52], 'LineWidth', 1.3);
    title(sprintf('加表零偏 ▽%s (ug)', ax(i)));
    subplot(2,3,3+i); plot(d, r.bias(3+i,:)/K.DPH, 'Color', cNav); hold on; grid on;
    plot([0 d(end)], r.imu.eps(i)/K.DPH*[1 1], '--', 'Color', cRef);
    plot([0 d(end)], r.eq.gyro(i)/K.DPH*[1 1], ':', 'Color', [0.09 0.63 0.52], 'LineWidth', 1.3);
    title(sprintf('陀螺零偏 ε%s (°/h)', ax(i))); xlabel('时间 (天)');
end
subplot(2,3,1); legend('估计值', '注入零偏', '等效零偏(含安装/标度)', 'Location', 'southeast');
save_fig(fig, outdir, '5_bias_estimate');

%% 6 航迹
fig = figure('Visible', vis, 'Position', [60 60 1000 360]);
plot(r.ptrue(2,:)/K.DEG, r.ptrue(1,:)/K.DEG, 'Color', cRef, 'LineWidth', 3); hold on; grid on;
plot(r.pos(2,:)/K.DEG, r.pos(1,:)/K.DEG, 'Color', cNav);
xlabel('经度 (°，未折算)'); ylabel('纬度 (°)'); legend('真实轨迹', '组合导航轨迹');
title(sprintf('%s — 航迹（%.0f km）', r.title, tr.ve*r.t(end)/1000));
save_fig(fig, outdir, '6_trajectory');

%% 7 间歇 DVL：前 3 天局部放大（误差在有/无 DVL 时段的变化）
if isfield(r, 'win') && ~isempty(r.win)
    dz = min(3, d(end));  iz = d <= dz;
    fig = figure('Visible', vis, 'Position', [60 60 1000 720]);
    subplot(3,1,1); plot(d(iz), hor(iz), 'Color', cErr, 'LineWidth', 1.2); grid on;
    ylabel('综合位置误差 (m)'); shade_dvl(gca, r.win, dz); xlim([0 dz]);
    title([r.title ' — 前 ' num2str(dz) ' 天局部放大（绿色：有 DVL）']);
    subplot(3,1,2); plot(d(iz), e.vel(1,iz), d(iz), e.vel(2,iz)); grid on;
    ylabel('速度误差 (m/s)'); legend('东向', '北向'); shade_dvl(gca, r.win, dz); xlim([0 dz]);
    subplot(3,1,3); plot(d(iz), e.att(3,iz), 'Color', cNav); grid on;
    ylabel('航向误差 (″)'); xlabel('时间 (天)'); shade_dvl(gca, r.win, dz); xlim([0 dz]);
    save_fig(fig, outdir, '7_dvl_window_zoom');
end
end

function save_fig(fig, outdir, name)
print(fig, fullfile(outdir, [name '.png']), '-dpng', '-r150');
try, savefig(fig, fullfile(outdir, [name '.fig'])); catch, end   % MATLAB 可再编辑的 .fig
if strcmp(get(fig, 'Visible'), 'off'), close(fig); end
end
