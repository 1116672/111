function [v, vE, vN] = lincov_horiz(res, keys)
% 水平位置方差 σE² + σN² [m²]（keys 缺省 = 全部误差源）
if nargin < 2 || isempty(keys), keys = fieldnames(res.var); end
if ischar(keys), keys = {keys}; end
nom = res.nom;
vE = 0; vN = 0;
for i = 1:numel(keys)
    P = res.var.(keys{i});
    vN = vN + P(:,7)*nom.RMh^2;
    vE = vE + P(:,8)*(nom.RNh*cos(nom.L))^2;
end
v = vE + vN;
end
