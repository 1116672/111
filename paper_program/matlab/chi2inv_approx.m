function x = chi2inv_approx(p, k)
% χ² 分位数（Wilson-Hilferty 近似，免统计工具箱）
z = sqrt(2)*erfinv(2*p - 1);
x = k*(1 - 2/(9*k) + z*sqrt(2/(9*k)))^3;
end
