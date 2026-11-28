function paper_style(C)
% 期刊插图风格：中文字体、刻度线朝内、五号字
fnt = C.PLOT.font;
if isempty(fnt)
    if ispc, fnt = 'SimSun'; elseif ismac, fnt = 'Songti SC'; else, fnt = 'WenQuanYi Zen Hei'; end
end
set(0, 'DefaultAxesFontName', fnt, 'DefaultTextFontName', fnt, ...
       'DefaultAxesFontSize', 10, 'DefaultTextFontSize', 10, ...
       'DefaultAxesTickDir', 'in', 'DefaultAxesBox', 'on', ...
       'DefaultLineLineWidth', 1.2, 'DefaultFigureColor', 'w');
end
