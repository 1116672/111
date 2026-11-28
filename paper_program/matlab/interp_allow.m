function a = interp_allow(lv, m2, R)
% 对数插值求 2DRMS = R 时的指标值
a = NaN;
i = find(m2 > R, 1);
if isempty(i), a = Inf; return; end
if i == 1, a = lv(1); return; end
x = log(lv(i-1:i));  y = log(m2(i-1:i));
a = exp(x(1) + (log(R) - y(1))*(x(2) - x(1))/(y(2) - y(1)));
end
