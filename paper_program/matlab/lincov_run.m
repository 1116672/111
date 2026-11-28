function res = lincov_run(C, spec, spec_true)
% =====================================================================
%  线性协方差分析（LinCov）：15 维闭环 KF 在 33 维真值误差模型下的真实误差协方差
% =====================================================================
%  闭环校正后：δ⁺ = (I − Mᵀ K Ht) δ⁻ − Mᵀ K v ，M = [I15 0]
%  K 只由滤波器自身模型决定，与真实误差源无关 => 各误差源方差贡献严格可加：
%     Pt(t) = Σ_i Pt,i(t)
%  常值类误差源：闭环误差转移矩阵 Ψ(t)，Pt,i = Ψ P0,i Ψᵀ
%  噪声类误差源（陀螺 ARW、加表 VRW、陀螺零偏随机游走、测速噪声、零速约束噪声）：单独协方差传播
%
%  输入：C         paper_config() 结构
%        spec      滤波器调谐所依据的指标，默认 C.SPEC
%        spec_true 真实误差水平，默认 = spec
%  输出：res.t (1×ns) [s]
%        res.var.(源) (ns×33) 该误差源在真实水平下的方差贡献
%        res.c.(源)   (ns×33) 单位灵敏度系数 = 方差贡献/指标²（每单位指标²）
%        res.Pf (ns×15) 滤波器自身方差
% =====================================================================
if nargin < 2 || isempty(spec), spec = C.SPEC; end
if nargin < 3 || isempty(spec_true), spec_true = spec; end
% 计算单位灵敏度用的参考值：真实水平为 0 的项改用参考值
spec_ref = spec_true;
f = fieldnames(C.SPEC_REF_ZERO);
for i = 1:numel(f)
    if spec_ref.(f{i}) == 0, spec_ref.(f{i}) = C.SPEC_REF_ZERO.(f{i}); end
end
f = fieldnames(spec_ref);
for i = 1:numel(f)
    if spec_ref.(f{i}) == 0, spec_ref.(f{i}) = 1; end
end
K   = nav_const();
cs  = C.CASE;
nom = lincov_nominal(cs);
T   = cs.kf_period;
n_steps = round(cs.days*86400/T);
every   = round(cs.save_period/T);
ns      = floor(n_steps/every);
obs = cs.obs_frame;
nhc = C.NHC_NOISE_MPS;

[Ft, Ht] = lincov_truth_model(nom, obs);
nt = size(Ft, 1);                          % 真值状态维数（33）
Phit = expm(Ft*T);
[Phif, Qf, Hf, Rf, P0f] = lincov_filter_model(nom, Ft, Ht, spec, C.KF, T, obs, nhc);
Rfm = diag(Rf);

% ---- 噪声类误差源 ----
noise_src = {'gyro_arw', 'acc_vrw', 'gyro_rrw', 'vel_noise', 'nhc_noise'};
nq = numel(noise_src);
Qn = zeros(nt, nt, nq);  Rn = zeros(3, 3, nq);
Cb = nom.Cbn;
for s = 1:nq
    Qc = zeros(nt);
    switch noise_src{s}
        case 'gyro_arw',  Qc(1:3,1:3) = Cb*Cb'*(spec_ref.gyro_arw*K.DPSH)^2;
        case 'acc_vrw',   Qc(4:6,4:6) = Cb*Cb'*(spec_ref.acc_vrw*K.UG)^2;
        case 'gyro_rrw',  Qc(13:15,13:15) = eye(3)*(spec_ref.gyro_rrw*K.DPH/60)^2;
        case 'vel_noise', Rn(:,:,s) = diag(obs_noise_std(spec_ref.vel_noise, 0, obs, T).^2);
        case 'nhc_noise', Rn(:,:,s) = diag(obs_noise_std(0, nhc, obs, T).^2);
    end
    [~, Qn(:,:,s)] = van_loan(Ft, Qc, T);
end

% ---- 主循环 ----
Psi = eye(nt);  Pn = zeros(nt, nt, nq);  Pf = diag(P0f);
Psi_h = zeros(nt, nt, ns);  Pn_h = zeros(ns, nt, nq);  Pf_h = zeros(ns, 15);
I15 = eye(15);  Int = eye(nt);
for k = 1:n_steps
    % 时间更新
    Pf  = Phif*Pf*Phif' + Qf;
    Psi = Phit*Psi;
    for s = 1:nq, Pn(:,:,s) = Phit*Pn(:,:,s)*Phit' + Qn(:,:,s); end
    % 滤波增益（批处理，等价于序贯标量更新）
    S  = Hf*Pf*Hf' + Rfm;
    Kg = (Pf*Hf')/S;
    IKH = I15 - Kg*Hf;
    Pf = IKH*Pf*IKH' + Kg*Rfm*Kg';
    Pf = 0.5*(Pf + Pf');
    Kt = [Kg; zeros(nt-15, 3)];
    A  = Int - Kt*Ht;
    Psi = A*Psi;
    for s = 1:nq, Pn(:,:,s) = A*Pn(:,:,s)*A' + Kt*Rn(:,:,s)*Kt'; end
    if mod(k, every) == 0
        m = k/every;
        Psi_h(:,:,m) = Psi;
        for s = 1:nq, Pn_h(m,:,s) = diag(Pn(:,:,s))'; end
        Pf_h(m,:) = diag(Pf)';
    end
end

% ---- 各误差源方差贡献 ----
src_states = struct('att_level', [1 2], 'att_heading', 3, 'acc_bias', 10:12, ...
    'gyro_bias', 13:15, 'gyro_scale', 16:18, 'gyro_mis', 19:24, ...
    'acc_scale', 25:27, 'acc_mis', 28:30, 'vel_scale', 31, 'odo_mis', [32 33]);
fs = fieldnames(src_states);
for i = 1:numel(fs)
    idx = src_states.(fs{i});
    sig = spec_ref.(fs{i})*unit_factor(fs{i});
    v = zeros(ns, nt);
    for m = 1:ns
        cols = Psi_h(:, idx, m);
        v(m,:) = (sum(cols.^2, 2)*sig^2)';
    end
    res.c.(fs{i}) = v/spec_ref.(fs{i})^2;
end
for s = 1:nq
    key = noise_src{s};
    if strcmp(key, 'nhc_noise'), sr = C.NHC_NOISE_MPS; else, sr = spec_ref.(key); end
    res.c.(key) = Pn_h(:,:,s)/sr^2;
end
% 真实水平下的方差贡献
keys = fieldnames(res.c);
for i = 1:numel(keys)
    key = keys{i};
    if strcmp(key, 'nhc_noise'), sv = C.NHC_NOISE_MPS; else, sv = spec_true.(key); end
    res.var.(key) = res.c.(key)*sv^2;
end

res.t = (1:ns)*every*T;
res.Pf = Pf_h;
res.nom = nom;
res.spec = spec;
res.spec_true = spec_true;
res.spec_ref = spec_ref;
res.src = [fs; noise_src(:)];
end
