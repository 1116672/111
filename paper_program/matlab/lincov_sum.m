function s = lincov_sum(res, idx, keys)
% 第 idx 个真值状态的总方差（keys 缺省 = 全部误差源）
if nargin < 3 || isempty(keys), keys = fieldnames(res.var); end
s = 0;
for i = 1:numel(keys), s = s + res.var.(keys{i})(:, idx); end
end
