function save_result(r, S, outdir, P)
% 保存：results.mat（全部数据）、results_hourly.csv（每小时一行）、summary.txt
K = nav_const();
save(fullfile(outdir, 'results.mat'), 'r', 'S', 'P', '-v7');   % -v7：MATLAB/Octave 通用
step = max(1, round(3600/P.SIM.save_period));
idx = step:step:numel(r.t);
D = [r.t(idx)'/86400, r.att(:,idx)'/K.DEG, r.vn(:,idx)', r.pos(1:2,idx)'/K.DEG, ...
     r.pos(3,idx)', r.err.att(:,idx)', r.err.vel(:,idx)', r.err.pos(:,idx)', r.hor(idx)'];
fid = fopen(fullfile(outdir, 'results_hourly.csv'), 'w');
fprintf(fid, ['t_day,pitch_deg,roll_deg,heading_deg,vE,vN,vU,lat_deg,lon_deg,h_m,' ...
              'dpitch_as,droll_as,dheading_as,dvE,dvN,dvU,dE_m,dN_m,dU_m,dHor_m\n']);
fprintf(fid, [repmat('%.9g,', 1, 19) '%.9g\n'], D');
fclose(fid);
fid = fopen(fullfile(outdir, 'summary.txt'), 'w');
v = @(x) sprintf('%.6g  ', x);
if S.within_1nmi, verdict = '未超过 1 海里'; else, verdict = '超过 1 海里'; end
fprintf(fid, '方案：%s\n仿真天数：%g 天，航程 %.1f km，解算用时 %.1f s\n', S.title, S.days, S.distance_km, S.cpu_s);
if isfield(r, 'win') && ~isempty(r.win)
    fprintf(fid, 'DVL 观测时段：%s（占全天 %.1f%%），其余时间仅深度/天向观测\n', dvl_window_text(r.win), 100*r.win.duty);
end
fprintf(fid, '最大综合位置误差：%.2f m = %.4f n mile（第 %.2f 天），结论：%s\n', ...
        S.max_hor_err_m, S.max_hor_err_nmi, S.max_hor_err_day, verdict);
fprintf(fid, '终点位置误差 E/N/U [m]：%s\n', v(S.final_pos_err_ENU_m));
fprintf(fid, '最大位置误差 |E|/|N|/|U| [m]：%s\n', v(S.max_abs_pos_err_ENU_m));
fprintf(fid, '终点姿态误差 俯仰/横滚/航向 [″]：%s\n', v(S.final_att_err_arcsec));
fprintf(fid, '姿态误差 RMS [″]：%s\n', v(S.rms_att_err_arcsec));
fprintf(fid, '速度误差 RMS E/N/U [m/s]：%s\n', v(S.rms_vel_err_mps));
fprintf(fid, '加表零偏估计 [ug]：%s（等效真值 %s）\n', v(S.final_acc_bias_est_ug), v(S.equiv_acc_bias_ug));
fprintf(fid, '陀螺零偏估计 [°/h]：%s（等效真值 %s）\n', v(S.final_gyro_bias_est_dph), v(S.equiv_gyro_bias_dph));
fclose(fid);
end
