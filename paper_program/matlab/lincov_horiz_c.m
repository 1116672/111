function c = lincov_horiz_c(res, key)
% 水平位置方差对某项指标的单位灵敏度系数 c(t) [m²/单位²]
nom = res.nom;
P = res.c.(key);
c = P(:,7)*nom.RMh^2 + P(:,8)*(nom.RNh*cos(nom.L))^2;
end
