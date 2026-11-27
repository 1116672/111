function q = rv2q(rv)
% 等效旋转矢量 -> 四元数
n2 = rv(1)^2 + rv(2)^2 + rv(3)^2;
if n2 < 1e-16
    c = 1 - n2/8;  s = 0.5 - n2/48;
else
    n = sqrt(n2);  c = cos(n/2);  s = sin(n/2)/n;
end
q = [c; s*rv(1); s*rv(2); s*rv(3)];
end
