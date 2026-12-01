function s = dvl_window_text(win)
% DVL 时段的文字描述，如 '每天 00:00–02:00'
s = '每天';
for i = 1:size(win.windows, 1)
    a = mod(win.windows(i,1), 24);  b = mod(a + win.windows(i,2), 24);
    if i > 1, s = [s '、']; end %#ok<AGROW>
    s = [s sprintf(' %02d:%02d–%02d:%02d', floor(a), round(mod(a,1)*60), floor(b), round(mod(b,1)*60))]; %#ok<AGROW>
end
end
