function save_paper_fig(fig, C, name)
% 保存论文插图：PNG(600 dpi) + EMF/矢量（Windows）+ FIG
if ~exist(C.OUT.fig, 'dir'), mkdir(C.OUT.fig); end
f = fullfile(C.OUT.fig, name);
print(fig, [f '.png'], '-dpng', '-r600');
try, print(fig, [f '.emf'], '-dmeta'); catch, end      % Word 中可缩放的矢量图（仅 Windows）
try, savefig(fig, [f '.fig']); catch, end
end
