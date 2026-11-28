function mc = mc_run(C, seeds, tag, spec, spec_true)
% 蒙特卡洛批量运行（有并行工具箱时自动 parfor），结果存 results/<tag>.mat
if nargin < 2 || isempty(seeds), seeds = C.MC.seed0 + (0:C.MC.n_runs-1); end
if nargin < 3 || isempty(tag), tag = 'mc'; end
if nargin < 4, spec = []; end
if nargin < 5, spec_true = []; end
n = numel(seeds);
dE = cell(n, 1); dN = cell(n, 1); dH = cell(n, 1); tt = cell(n, 1);
tic;
parfor i = 1:n
    o = mc_one_run(C, seeds(i), spec, spec_true);
    dE{i} = o.dE; dN{i} = o.dN; dH{i} = o.dH; tt{i} = o.t;
    fprintf('  MC %d/%d 完成\n', i, n);
end
mc.t = tt{1};  mc.dE = cell2mat(dE);  mc.dN = cell2mat(dN);  mc.dH = cell2mat(dH);
mc.elapsed = toc;  mc.seeds = seeds;
if ~exist(C.OUT.root, 'dir'), mkdir(C.OUT.root); end
save(fullfile(C.OUT.root, [tag '.mat']), 'mc', '-v7');
fprintf('[%s] %d 次蒙特卡洛完成，用时 %.0f s\n', tag, n, mc.elapsed);
end
