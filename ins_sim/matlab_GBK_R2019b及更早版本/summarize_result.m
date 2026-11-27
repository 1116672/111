function S = summarize_result(r, P)
% 统计指标
K = nav_const();
hor = r.hor;
[mx, i] = max(hor);
over = find(hor > P.NMI, 1);
S.name = r.name;  S.title = r.title;  S.days = P.SIM.days;  S.cpu_s = r.cpu;
S.max_hor_err_m = mx;  S.max_hor_err_nmi = mx/P.NMI;  S.max_hor_err_day = r.t(i)/86400;
S.final_hor_err_m = hor(end);
S.within_1nmi = mx <= P.NMI;
if isempty(over), S.first_exceed_day = []; else, S.first_exceed_day = r.t(over)/86400; end
S.final_pos_err_ENU_m   = r.err.pos(:,end)';
S.max_abs_pos_err_ENU_m = max(abs(r.err.pos), [], 2)';
S.final_att_err_arcsec  = r.err.att(:,end)';
S.rms_att_err_arcsec    = sqrt(mean(r.err.att.^2, 2))';
S.final_vel_err_mps     = r.err.vel(:,end)';
S.rms_vel_err_mps       = sqrt(mean(r.err.vel.^2, 2))';
S.distance_km           = r.tr.ve*r.t(end)/1000;
S.final_acc_bias_est_ug   = r.bias(1:3,end)'/K.UG;
S.final_gyro_bias_est_dph = r.bias(4:6,end)'/K.DPH;
S.equiv_acc_bias_ug       = r.eq.acc'/K.UG;
S.equiv_gyro_bias_dph     = r.eq.gyro'/K.DPH;
end
