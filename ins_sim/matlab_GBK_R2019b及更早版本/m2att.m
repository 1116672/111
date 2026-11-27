function att = m2att(C)
% Cbn -> [pitch; roll; heading] [rad]，heading 北偏东为正
pitch = asin(max(-1, min(1, C(3,2))));
roll  = atan2(-C(3,1), C(3,3));
yaw   = atan2(-C(1,2), C(2,2));
att = [pitch; roll; -yaw];
end
