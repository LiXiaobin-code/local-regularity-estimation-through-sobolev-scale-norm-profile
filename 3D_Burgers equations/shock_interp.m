function [sphplot_q1_shock,sphplot_q2_shock] = shock_interp(xg,yg,zg,xp,yp,zp,q1_shock,q2_shock)
% it was initial design for dual one, but it can also work for single one
if nargin < 8
    q2_shock = q1_shock; % minimal change to make it one for single one
end
% Find k nearest neighbors in solution data for each plotting point
idx = knnsearch([xg,yg,zg], [xp(:),yp(:),zp(:)], 'K', 8);

% translate the index vector q1_shock to binary vector
q1_shock_flag = false(length(xg),1);
q2_shock_flag = false(length(xg),1);
q1_shock_flag(q1_shock) = true;
q2_shock_flag(q2_shock) = true;

sphplot_q1_shock = any(q1_shock_flag(idx),2);
sphplot_q2_shock = any(q2_shock_flag(idx),2);

sphplot_q1_shock = reshape(double(sphplot_q1_shock), size(xp));
sphplot_q2_shock = reshape(double(sphplot_q2_shock), size(xp));

end
    
