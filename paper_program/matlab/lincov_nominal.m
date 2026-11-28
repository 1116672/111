function nom = lincov_nominal(cs)
% 名义轨迹：等高、匀速向东直线航行（航向 90°，俯仰/横滚 0）
K = nav_const();
nom.L  = cs.lat0_deg*K.DEG;  nom.lon0 = cs.lon0_deg*K.DEG;  nom.h = cs.h0_m;
nom.v  = cs.ve_mps;
nom.vn = [nom.v; 0; 0];
[nom.RMh, nom.RNh, wnie, wnen, nom.g] = earth_param(nom.L, nom.h, nom.vn);
nom.Cbn = [0 1 0; -1 0 0; 0 0 1];               % 载体前向 y 指向东
wnin = wnie + wnen;
nom.fn = cross(wnie + wnin, nom.vn) + [0; 0; nom.g];
nom.wb = nom.Cbn'*wnin;                          % 真实角速度（载体系）
nom.fb = nom.Cbn'*nom.fn;                        % 真实比力（载体系）
nom.vb = nom.Cbn'*nom.vn;                        % 载体系速度
end
