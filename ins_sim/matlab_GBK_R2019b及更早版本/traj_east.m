function tr = traj_east(lat0_deg, lon0_deg, h0, ve)
% 真实轨迹：等高、匀速向东（航向 90°，俯仰/横滚 0），并给出理想 IMU 输出
K = nav_const();
tr.L = lat0_deg*K.DEG;  tr.lon0 = lon0_deg*K.DEG;  tr.h = h0;  tr.ve = ve;
tr.vn = [ve; 0; 0];
[tr.RMh, tr.RNh, wnie, wnen, tr.g] = earth_param(tr.L, tr.h, tr.vn);
tr.att = [0; 0; 90*K.DEG];                       % pitch, roll, heading
tr.Cbn = [0 1 0; -1 0 0; 0 0 1];                 % 载体前向(y) 指向东
wnin = wnie + wnen;
fn = cross(wnie + wnin, tr.vn) - [0; 0; -tr.g];
tr.wb = tr.Cbn'*wnin;                            % 真实角速度（载体系）[rad/s]
tr.fb = tr.Cbn'*fn;                              % 真实比力（载体系）[m/s^2]
end
