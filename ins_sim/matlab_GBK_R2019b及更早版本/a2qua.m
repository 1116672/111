function q = a2qua(pitch, roll, heading)
% 欧拉角 [rad] -> 四元数 qnb；heading 北偏东为正（内部 yaw = -heading）
yaw = -heading;
sp = sin(pitch/2); cp = cos(pitch/2);
sr = sin(roll/2);  cr = cos(roll/2);
sy = sin(yaw/2);   cy = cos(yaw/2);
q = [cp*cr*cy - sp*sr*sy;
     sp*cr*cy - cp*sr*sy;
     cp*sr*cy + sp*cr*sy;
     cp*cr*sy + sp*sr*cy];
end
