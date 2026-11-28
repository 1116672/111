function u = unit_factor(key)
% 指标值（论文单位）-> 国际单位
K = nav_const();
switch key
    case {'att_level', 'att_heading', 'gyro_mis', 'acc_mis'}, u = K.ARCSEC;
    case 'gyro_bias',  u = K.DPH;
    case 'gyro_arw',   u = K.DPSH;
    case {'gyro_scale', 'acc_scale'}, u = 1e-6;
    case {'acc_bias', 'acc_vrw'}, u = K.UG;
    case 'vel_scale',  u = 1e-2;
    case 'gyro_rrw',   u = K.DPH/60;
    case 'odo_mis',    u = K.ARCSEC;
    otherwise,         u = 1;
end
end
