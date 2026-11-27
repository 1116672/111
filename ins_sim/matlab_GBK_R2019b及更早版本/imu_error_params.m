function imu = imu_error_params(P)
% 由配置表生成 IMU 误差参数（3sigma：直接取表值；random：σ=表值/3 抽样）
K = nav_const();
e = P.IMU;
switch e.mode
    case '3sigma', pick = @(v) v(:);  div = 1;
    case 'random', pick = @(v) randn(numel(v),1).*abs(v(:))/3;  div = 3;
    otherwise, error('P.IMU.mode 只能是 ''3sigma'' 或 ''random''');
end
gi = e.gyro_install_arcsec;  ai = e.acc_install_arcsec;
gE = pick([gi.xy gi.xz gi.yx gi.yz gi.zx gi.zy])*K.ARCSEC;
aE = pick([ai.xy ai.xz ai.yz])*K.ARCSEC;
Eg = [0 gE(1) gE(2); gE(3) 0 gE(4); gE(5) gE(6) 0];
Ea = [0 aE(1) aE(2); 0 0 aE(3); 0 0 0];
imu.eps      = pick(e.gyro_bias_dph)*K.DPH;               % 陀螺零偏 [rad/s]
imu.Kg       = diag(pick(e.gyro_scale_ppm)*1e-6) + Eg;    % 陀螺标度+安装
imu.arw      = abs(e.gyro_arw_dpsh(:))*K.DPSH/div;        % ARW [rad/√s]
imu.acc_bias = pick(e.acc_bias_ug)*K.UG;                  % 加表零偏 [m/s^2]
imu.Ka       = diag(pick(e.acc_scale_ppm)*1e-6) + Ea;     % 加表标度+安装
imu.vrw      = abs(e.acc_vrw_ug_rtHz(:))*K.UG/div;        % VRW [m/s^2/√Hz]
end
