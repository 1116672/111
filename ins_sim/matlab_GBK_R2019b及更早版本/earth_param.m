function [RMh, RNh, wnie, wnen, g] = earth_param(L, h, vn)
% 地球参数：子午/卯酉曲率半径、地球自转角速度、位置角速度、重力
K = nav_const();
sl = sin(L); cl = cos(L);
sq = 1 - K.E2*sl^2;
RN = K.RE/sqrt(sq);
RM = RN*(1-K.E2)/sq;
RMh = RM + h;  RNh = RN + h;
wnie = [0; K.WIE*cl; K.WIE*sl];
wnen = [-vn(2)/RMh; vn(1)/RNh; vn(1)*sl/cl/RNh];
s2 = sl^2;
g = K.G0*(1 + 5.27094e-3*s2 + 2.32718e-5*s2^2) - 3.086e-6*h;
end
