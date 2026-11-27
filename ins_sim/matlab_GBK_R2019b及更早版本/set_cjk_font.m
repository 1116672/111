function set_cjk_font(P)
% 设置图中中文字体，避免中文显示为方框
fnt = P.PLOT.font;
if isempty(fnt)
    if ispc,      fnt = 'Microsoft YaHei';   % Windows
    elseif ismac, fnt = 'PingFang SC';       % macOS
    end
end
if ~isempty(fnt)
    set(0, 'DefaultAxesFontName', fnt, 'DefaultTextFontName', fnt);
end
end
