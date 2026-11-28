function [Ft, Ht] = lincov_truth_model(nom, obs_frame)
% 31 维真值误差模型
%   1-3 φ | 4-6 δv | 7-9 δL δλ δh | 10-12 ∇ | 13-15 ε
%   16-18 陀螺标度 kg | 19-24 陀螺安装 Eg(xy xz yx yz zx zy)
%   25-27 加表标度 ka | 28-30 加表安装 Ea(xy xz yz) | 31 测速刻度系数 kv
%   32 里程计安装俯仰偏角 θx | 33 里程计安装航向偏角 θz
F15 = build_F(nom.Cbn, nom.vn, nom.L, nom.h, nom.fn);
Ft = zeros(33);  Ft(1:15,1:15) = F15;
w = nom.wb;  f = nom.fb;  C = nom.Cbn;
Gg = zeros(3, 9);  Gg(:,1:3) = diag(w);
Gg(1,4) = w(2); Gg(1,5) = w(3);          % xy xz
Gg(2,6) = w(1); Gg(2,7) = w(3);          % yx yz
Gg(3,8) = w(1); Gg(3,9) = w(2);          % zx zy
Ga = zeros(3, 6);  Ga(:,1:3) = diag(f);
Ga(1,4) = f(2); Ga(1,5) = f(3);          % xy xz
Ga(2,6) = f(3);                          % yz
Ft(1:3, 16:24) = -C*Gg;                  % 陀螺标度/安装误差 -> 姿态误差
Ft(4:6, 25:30) =  C*Ga;                  % 加表标度/安装误差 -> 速度误差
Ht = zeros(3, 33);
% 安装偏角使里程计/零速约束速度在惯组系中偏转：ṽb − vb = [θz·v, 0, −θx·v]
Hmis = [0 -nom.v; 0 0; nom.v 0];          % 列：θx, θz
if strcmp(obs_frame, 'body')             % z = C̃nb·ṽn − ṽb
    Cnb = C';
    Ht(:,1:3) = -(Cnb*askew(nom.vn));
    Ht(:,4:6) = Cnb;
    Ht(:,31)  = -nom.vb;
    Ht(:,32:33) = Hmis;
else                                     % z = ṽn − ṽn_ref
    Ht(:,4:6) = eye(3);
    Ht(:,31)  = -nom.vn;
    Ht(:,32:33) = C*Hmis;
end
end
