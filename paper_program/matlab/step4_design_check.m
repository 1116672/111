% =====================================================================
%  第 4 步：反推结果的蒙特卡洛核验
%  在可行域边界附近取一个设计点（较低等级惯组 + 容许的里程计刻度系数），
%  用完整非线性仿真验证 2DRMS 是否恰好约等于 1 海里
% =====================================================================
clear; clc;
C = paper_config();  paper_style(C);
I = load(fullfile(C.OUT.root, 'inverse_design.mat'));          % 先运行 step3
q = find(I.gg >= 0.05, 1);                                       % 设计点：陀螺零偏 0.05 °/h 级
sp = C.SPEC;
sp.gyro_bias = I.gg(q);
sp.acc_bias  = I.gg(q)*C.SWEEP.acc_per_gyro;
sp.gyro_arw  = I.gg(q)*C.SWEEP.arw_per_gyro;
sp.vel_scale = I.kmax(q);
fprintf('设计点：陀螺零偏 %.3f °/h，加表零偏 %.1f μg，里程计刻度系数 %.4f %%\n', sp.gyro_bias, sp.acc_bias, sp.vel_scale);
r2 = lincov_run(C, sp);
lc2 = C.TARGET.k_drms*sqrt(lincov_horiz(r2));
Cm = C;  Cm.MC.n_runs = 50;
mc = mc_run(Cm, Cm.MC.seed0 + 5000 + (0:Cm.MC.n_runs-1), 'mc_design_point', sp);
mc2 = C.TARGET.k_drms*sqrt(mean(mc.dE.^2 + mc.dN.^2, 1));
fprintf('30 天末 2DRMS：LinCov %.1f m，蒙特卡洛 %.1f m，判据 %.0f m\n', lc2(end), mc2(end), C.TARGET.radius_m);
hor = sqrt(mc.dE(:,end).^2 + mc.dN(:,end).^2);
fprintf('蒙特卡洛 30 天末水平误差 ≤ 1 海里的比例：%.0f %%\n', 100*mean(hor <= C.TARGET.radius_m));
save(fullfile(C.OUT.root, 'design_check.mat'), 'sp', 'lc2', 'mc2', 'hor', '-v7');
