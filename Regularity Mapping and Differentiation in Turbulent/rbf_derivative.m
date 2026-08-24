function pf = rbf_derivative(epoints, dsites, fvalues, stencil_idx, nu, scale)
% Evaluate the local RBF interpolant and its first derivatives.

n = size(epoints, 1);
pf = zeros(n, 3);

parfor i = 1:n
    point = epoints(i, :);
    idx = stencil_idx(i, :);
    stencil = dsites(idx, :);
    values = fvalues(idx);

    dist2 = distance_squared(stencil, stencil) * scale^2;
    matrix = matern_rbf(dist2, 0, nu);
    coeff = matrix \ values;

    point_dist2 = distance_squared(point, stencil) * scale^2;
    kernel = matern_rbf(point_dist2, 0, nu);
    kernel_d1 = matern_rbf(point_dist2, 1, nu) * scale^2;

    result = zeros(1, 3);
    result(1) = kernel * coeff;
    result(2) = (2 * kernel_d1 .* (point(1) - stencil(:, 1)')) * coeff;
    result(3) = (2 * kernel_d1 .* (point(2) - stencil(:, 2)')) * coeff;
    pf(i, :) = result;
end
end
