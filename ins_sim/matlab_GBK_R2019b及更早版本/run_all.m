% =====================================================================
%  一键运行：陆用里程计组合 + 水下两种组合（参数见 config_params.m）
% =====================================================================
clear; clc; close all;
P = config_params();
% P.SIM.days = 30;            % 也可在这里临时覆盖参数
% P.PLOT.visible = 'off';
[resLand, SLand] = main_land_odometer(P);
uw = main_underwater('both', P);
plot_compare({resLand, uw{1}.res, uw{2}.res}, fullfile(P.OUT.root, 'all_compare'), ...
             'compare_all', '三种组合方案综合位置误差对比', P);
fprintf('\n=========== 汇总 ===========\n');
A = {SLand, uw{1}.S, uw{2}.S};
for i = 1:3
    s = A{i};
    if s.within_1nmi, v = '未超过'; else, v = '超过'; end
    fprintf('%-28s 最大综合位置误差 %8.1f m (%.3f n mile)  %s 1 海里\n', ...
            s.title, s.max_hor_err_m, s.max_hor_err_nmi, v);
end
