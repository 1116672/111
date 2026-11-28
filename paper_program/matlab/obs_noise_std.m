function s = obs_noise_std(vel_noise, nhc, obs_frame, T)
% KF 周期 T 内平均后的观测噪声标准差（1 Hz 白噪声 σ -> σ/√T）
a = vel_noise/sqrt(T);  b = nhc/sqrt(T);
if strcmp(obs_frame, 'body'), s = [b a b]; else, s = [a a b]; end
end
