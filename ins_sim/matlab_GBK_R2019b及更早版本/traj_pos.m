function p = traj_pos(tr, t)
% ’Ê µŒª÷√ [L; ¶À; h]£®3°¡n£©
t = t(:)';
p = [repmat(tr.L, 1, numel(t));
     tr.lon0 + tr.ve*t/(tr.RNh*cos(tr.L));
     repmat(tr.h, 1, numel(t))];
end
