function win = dvl_window(P)
% 由 P.DVLWIN.windows 生成 DVL 观测时段判别参数（以 IMU 采样点计）
%   一天的采样点数        N = 86400/dt
%   第 i 段开始采样点     S(i) = 开始时刻*3600/dt
%   第 i 段持续采样点数   Q(i) = 持续时长*3600/dt
%   第 k 个采样点：M = mod(k - S(i), N)，M < Q(i) 则在 DVL 时段内（有 DVL 观测），
%   否则无 DVL 观测。S = 0 时即 M = mod(k, N) 与 Q 比较。
w  = P.DVLWIN.windows;
dt = P.SIM.dt_imu;
if size(w, 2) ~= 2, error('P.DVLWIN.windows 每行应为 [开始时刻/h 持续时长/h]'); end
if any(w(:,2) <= 0 | w(:,2) > 24), error('DVL 时段持续时长须在 (0, 24] h 内'); end
win.N   = round(86400/dt);
win.S   = round(mod(w(:,1), 24)*3600/dt);
win.Q   = round(w(:,2)*3600/dt);
win.idx = [1 2];            % 只屏蔽水平（DVL）观测分量；第 3 分量（深度/天向）全程保留
win.windows = w;
win.duty = min(sum(w(:,2))/24, 1);   % 每天有 DVL 的时间占比
win.no_pos_update = isfield(P.DVLWIN, 'no_pos_update') && P.DVLWIN.no_pos_update;
end
