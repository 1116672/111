function [Phif, Qf, Hf, Rf, P0f, qpsd] = lincov_filter_model(nom, Ft, Ht, spec, kf, T, obs_frame, nhc)
% 15 维滤波器离散模型与调谐 —— 与 ins_kf_run 中的实现完全一致
K = nav_const();
F = Ft(1:15, 1:15);  FT = F*T;
Phif = eye(15) + FT + 0.5*(FT*FT);
C = nom.Cbn;
qg = (spec.gyro_arw*K.DPSH)^2;
qa = max(kf.acc_vrw_floor_ug_rtHz*K.UG, spec.acc_vrw*K.UG)^2;
qba = (kf.acc_bias_rw_ug_rth*K.UG/60)^2;
qbg = max(kf.gyro_bias_rw_dph_rth, spec.gyro_rrw)^2*(K.DPH/60)^2;
qpsd = [qg qg qg, qa qa qa, qba qba qba, qbg qbg qbg];
Qf = zeros(15);
Qf(1:3,1:3) = C*diag([qg qg qg])*C'*T;
Qf(4:6,4:6) = C*diag([qa qa qa])*C'*T;
Qf(10:15,10:15) = diag(qpsd(7:12))*T;
% 加表零偏初始方差含安装/标度误差引起的等效零偏
ab = sqrt((spec.acc_bias*K.UG)^2 + (nom.g*spec.acc_mis*K.ARCSEC)^2 + (nom.g*spec.acc_scale*1e-6)^2);
P0f = [spec.att_level*K.ARCSEC*[1 1], spec.att_heading*K.ARCSEC, ...
       kf.p0_vel_mps*[1 1 1], ...
       kf.p0_pos_m/nom.RMh, kf.p0_pos_m/(nom.RNh*cos(nom.L)), kf.p0_pos_m, ...
       ab*[1 1 1], spec.gyro_bias*K.DPH*[1 1 1]].^2;
Hf = Ht(:, 1:15);
Rf = obs_noise_std(spec.vel_noise, nhc, obs_frame, T).^2;
end
