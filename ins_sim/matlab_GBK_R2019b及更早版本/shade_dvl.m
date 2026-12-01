function shade_dvl(ax, win, tmax_day)
% 在坐标轴 ax 上用浅绿色竖条标出每天有 DVL 观测的时段（横轴单位：天）
if isempty(win), return; end
yl = get(ax, 'YLim');  hold(ax, 'on');
for d = 0:ceil(tmax_day)
    for i = 1:size(win.windows, 1)
        a = d + mod(win.windows(i,1), 24)/24;  b = a + win.windows(i,2)/24;
        if a > tmax_day, continue; end
        patch(ax, [a b b a], [yl(1) yl(1) yl(2) yl(2)], [0.80 0.93 0.82], ...
              'EdgeColor', 'none', 'FaceAlpha', 0.6, 'HandleVisibility', 'off');
    end
end
set(ax, 'YLim', yl);
ch = get(ax, 'Children');  set(ax, 'Children', [ch(~strcmp(get(ch, 'Type'), 'patch')); ch(strcmp(get(ch, 'Type'), 'patch'))]);
end
