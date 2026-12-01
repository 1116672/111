function on = dvl_is_on(k, win)
% 第 k 个 IMU 采样点是否处于 DVL 观测时段（win 为空表示全时段有 DVL）
if isempty(win), on = true; return; end
M  = mod(k - win.S, win.N);        % 当天（相对时段起点）已过的采样点数 = 余数 M
on = any(M < win.Q);               % M < Q：在 DVL 时段内；M ≥ Q：超过时段，无 DVL
end
