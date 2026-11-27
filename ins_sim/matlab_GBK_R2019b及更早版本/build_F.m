function F = build_F(Cbn, vn, L, h, fn)
% 15 Î¬ INS Îó²î×´Ì¬×ªÒÆ¾ØÕó£¨Á¬Ðø£©
% X = [¦Õ(3) ¦Äv(3) ¦ÄL ¦Ä¦Ë ¦Äh ¨Œ(3) ¦Å(3)]£¬µ¼º½Ïµ ENU
K = nav_const();
[RMh, RNh, wnie, wnen] = earth_param(L, h, vn);
wnin = wnie + wnen;
sl = sin(L); cl = cos(L); tl = sl/cl; secl = 1/cl;
vE = vn(1); vN = vn(2);

Mp1 = zeros(3); Mp1(2,1) = -wnie(3); Mp1(3,1) = wnie(2);
Mp2 = zeros(3);
Mp2(1,3) = vN/RMh^2;  Mp2(2,3) = -vE/RNh^2;
Mp2(3,1) = vE*secl^2/RNh;  Mp2(3,3) = -vE*tl/RNh^2;
Maa = askew(-wnin);
Mav = [0 -1/RMh 0; 1/RNh 0 0; tl/RNh 0 0];
Map = Mp1 + Mp2;
Avn = askew(vn);
Mva = askew(fn);
Mvv = Avn*Mav - askew(wnie + wnin);
Mvp = Avn*(Mp1 + Map);
s2 = sl^2;
Mvp(3,1) = Mvp(3,1) - K.G0*(5.27094e-3*2*sl*cl + 2.32718e-5*4*s2*sl*cl);
Mvp(3,3) = Mvp(3,3) + 3.086e-6;
Mpv = [0 1/RMh 0; secl/RNh 0 0; 0 0 1];
Mpp = [0 0 -vN/RMh^2; vE*tl*secl/RNh 0 -vE*secl/RNh^2; 0 0 0];

F = zeros(15);
F(1:3,1:3)   = Maa;  F(1:3,4:6) = Mav;  F(1:3,7:9) = Map;  F(1:3,13:15) = -Cbn;
F(4:6,1:3)   = Mva;  F(4:6,4:6) = Mvv;  F(4:6,7:9) = Mvp;  F(4:6,10:12) = Cbn;
F(7:9,4:6)   = Mpv;  F(7:9,7:9) = Mpp;
end
