function K = Matern_kernel(DM, nu, dim, RBFscale)
%Matern_kernel Double-precision Matern kernel matrix.
%   K(r) = 2^(1-nu-d/2)/gamma(nu+d/2) * besselk(nu,z) * z^nu,
%   z = RBFscale*r.

if nargin < 4
    RBFscale = 1;
end

z = RBFscale .* double(DM);
K = zeros(size(z));
K0 = 2^(-dim/2) * gamma(nu) / gamma(nu + dim/2);

small = z < 1e-8;
if any(~small(:))
    z1 = z(~small);
    bk = besselk(nu, z1, 1);
    bk(bk < realmin('double')) = realmin('double');

    logc = (1 - nu - dim/2) * log(2) - gammaln(nu + dim/2);
    logk = logc + log(bk) - z1 + nu .* log(z1);
    K(~small) = exp(logk);
end

K(small) = K0;

if size(K, 1) == size(K, 2)
    K = 0.5 * (K + K');
end
end
