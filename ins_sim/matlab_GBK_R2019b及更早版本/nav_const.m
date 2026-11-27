function K = nav_const()
% 地球常数 (WGS-84) 与单位换算
K.RE   = 6378137.0;
K.F    = 1/298.257223563;
K.E2   = K.F*(2-K.F);
K.WIE  = 7.2921151467e-5;
K.G0   = 9.7803267714;
K.DEG  = pi/180;
K.ARCSEC = K.DEG/3600;
K.DPH  = K.DEG/3600;          % °/h  -> rad/s
K.DPSH = K.DEG/60;            % °/√h -> rad/√s
K.UG   = 9.7803267714e-6;     % ug   -> m/s^2
end
