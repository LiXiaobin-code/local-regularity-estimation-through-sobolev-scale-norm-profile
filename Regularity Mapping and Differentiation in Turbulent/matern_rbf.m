function value = matern_rbf(s, derivative_order, nu)
% Matern kernel written as a function of the squared distance.

r = sqrt(2 * s + eps^2);
value = (-1)^derivative_order * besselk(nu - derivative_order, r) ...
    .* r.^(nu - derivative_order);
end
