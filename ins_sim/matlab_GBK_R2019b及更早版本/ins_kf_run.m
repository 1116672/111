function out = ins_kf_run(wm_all, vm_all, dt, n_kf, n_save, q0, vn0, pos0, ...
                          meas, mask, obs_frame, r_obs, P0diag, qpsd, use_kf, win)
% 捷联惯导解算 + 15 维卡尔曼滤波（速度观测，闭环全反馈校正）
%
% 状态 X(15)：1-3 φE φN φU | 4-6 δvE δvN δvU | 7-9 δL δλ δh
%             10-12 ▽x ▽y ▽z（加表零偏） | 13-15 εx εy εz（陀螺零偏）
% 误差定义：C~bn = (I-[φ×])Cbn, δv = v~-v, δp = p~-p
% 观测：obs_frame = 0 (nav) : z = v~n_ins - v~n_ref,     H = [0 I 0 0 0]
%       obs_frame = 1 (body): z = C~nb v~n_ins - v~b_ref, H = [-Cnb[vn×] Cnb 0 0 0]
%
% wm_all, vm_all : 3×N 角增量 / 速度增量（含全部器件误差）
% meas           : 3×(N/n_kf) 参考速度观测
% mask           : 1×3，1 = 使用该观测分量
% r_obs          : 1×3 观测噪声方差
% qpsd           : 1×12 连续噪声 PSD [陀螺3 加表3 加表零偏3 陀螺零偏3]
% win            : （可选）DVL 观测时段，由 dvl_window(P) 生成；缺省 = 全时段有观测
%                  时段外跳过水平观测分量的量测更新（等价于观测矩阵该行乘 0），
%                  时间更新照常进行，深度/天向观测不受影响
if nargin < 16, win = []; end
K = nav_const();
N  = size(wm_all, 2);
ns = floor(N/n_save);
out.att  = zeros(3, ns);  out.vn = zeros(3, ns);  out.pos = zeros(3, ns);
out.bias = zeros(6, ns);  out.std = zeros(15, ns);

q = q0(:); vn = vn0(:); pos = pos0(:);
P = diag(P0diag);
eps_hat = zeros(3,1); acc_hat = zeros(3,1); fsum = zeros(3,1);
Tkf = n_kf*dt;
I15 = eye(15);
Hnav = [zeros(3) eye(3) zeros(3,9)];

for k = 1:N
    wm = wm_all(:,k) - eps_hat*dt;
    vm = vm_all(:,k) - acc_hat*dt;
    L = pos(1); h = pos(3);
    % ---- 地球参数（内联以提高速度）----
    sl = sin(L); cl = cos(L); sq = 1 - K.E2*sl^2;
    RN = K.RE/sqrt(sq); RM = RN*(1-K.E2)/sq; RMh = RM + h; RNh = RN + h;
    wnie = [0; K.WIE*cl; K.WIE*sl];
    wnen = [-vn(2)/RMh; vn(1)/RNh; vn(1)*sl/cl/RNh];
    g = K.G0*(1 + 5.27094e-3*sl^2 + 2.32718e-5*sl^4) - 3.086e-6*h;
    wnin = wnie + wnen;
    Cbn = q2mat(q);
    % ---- 速度更新（旋转补偿 + 有害加速度补偿）----
    dvb = vm + 0.5*cross(wm, vm);
    dvn = Cbn*dvb - 0.5*cross(wnin*dt, Cbn*vm);
    gcc = [0; 0; -g] - cross(wnie + wnin, vn);
    vn1 = vn + dvn + gcc*dt;
    % ---- 位置更新（梯形积分）----
    va = 0.5*(vn + vn1);
    pos(1) = L + va(2)/RMh*dt;
    pos(2) = pos(2) + va(1)/(RNh*cl)*dt;
    pos(3) = h + va(3)*dt;
    vn = vn1;
    % ---- 姿态更新 ----
    q = qmul(rv2q(-wnin*dt), qmul(q, rv2q(wm)));
    q = q/norm(q);
    fsum = fsum + Cbn*vm;

    % ---- 卡尔曼滤波 ----
    if use_kf && mod(k, n_kf) == 0
        j = k/n_kf;
        Cbn = q2mat(q);
        fn = fsum/Tkf;  fsum(:) = 0;
        F = build_F(Cbn, vn, pos(1), pos(3), fn);
        FT = F*Tkf;
        Phi = I15 + FT + 0.5*(FT*FT);
        Qk = zeros(15);
        Qk(1:3,1:3) = Cbn*diag(qpsd(1:3))*Cbn'*Tkf;
        Qk(4:6,4:6) = Cbn*diag(qpsd(4:6))*Cbn'*Tkf;
        Qk(10:15,10:15) = diag(qpsd(7:12))*Tkf;
        P = Phi*P*Phi' + Qk;
        if obs_frame == 0
            z = vn - meas(:,j);
            Hf = Hnav;
        else
            Cnb = Cbn';
            z = Cnb*vn - meas(:,j);
            Hf = [-(Cnb*askew(vn)), Cnb, zeros(3,9)];
        end
        x = zeros(15,1);
        dvl_on = dvl_is_on(k, win);       % 当前时刻是否有 DVL 观测
        for i = 1:3                       % 序贯标量更新
            if mask(i) == 0, continue; end
            if ~dvl_on && any(i == win.idx), continue; end   % 无 DVL：水平分量不更新
            Hi = Hf(i,:);
            PHt = P*Hi';
            s = Hi*PHt + r_obs(i);
            Kk = PHt/s;
            if ~isempty(win) && win.no_pos_update && any(i == win.idx)
                Kk(7:8) = 0;                       % 水平位置为考虑状态：不由速度观测修正
                IKH = I15 - Kk*Hi;
                x = x + Kk*(z(i) - Hi*x);
                P = IKH*P*IKH' + Kk*r_obs(i)*Kk';  % Joseph 形式保持协方差一致
            else
                x = x + Kk*(z(i) - Hi*x);
                P = P - Kk*PHt';
            end
        end
        P = 0.5*(P + P');
        % 全反馈校正
        q = qmul(rv2q(x(1:3)), q);
        vn = vn - x(4:6);
        pos = pos - x(7:9);
        acc_hat = acc_hat + x(10:12);
        eps_hat = eps_hat + x(13:15);
    end

    if mod(k, n_save) == 0
        m = k/n_save;
        out.att(:,m) = m2att(q2mat(q));
        out.vn(:,m)  = vn;
        out.pos(:,m) = pos;
        out.bias(:,m) = [acc_hat; eps_hat];
        out.std(:,m) = sqrt(max(diag(P), 0));
    end
end
end
