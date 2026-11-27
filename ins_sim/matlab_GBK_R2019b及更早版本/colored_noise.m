function x = colored_noise(n, sigma, tau, dt)
% 3×n 噪声：tau<=0 为白噪声；tau>0 为一阶高斯-马尔可夫（稳态标准差 sigma）
w = sigma*randn(3, n);
if tau <= 0, x = w; return; end
a = exp(-dt/tau);  b = sqrt(1 - a^2);
x = filter(b, [1 -a], w, [], 2);
x(:,1) = w(:,1);
end
