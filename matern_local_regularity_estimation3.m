clc; clear; close all;
mp.Digits(34);
n = 20;
N = 2000;
dim = 1;
RBFscale = 12;

dsites = sort(pickpoints(-1, 1, N, 'even'));
epoints = sort(pickpoints(-1, 1, N, 'even'));

f = @(x) 0.8 .* ((x >= -1) & (x < -0.8)) + ...
         1.2 .* ((x >= -0.8) & (x < -0.6)) + ...
         ((x >= -0.6) & (x < -0.4)) .* (1.2 + 100*(x+0.6).^2) + ...
         (5 * abs(5*x + 1) + 4) .* ((x >= -0.4) & (x < 0)) + ...
         (6 + 3*sin(24*pi*x)) .* ((x >= 0) & (x < 1/2)) + ...
         (2 + sin(6*pi*x)) .* (x >= 1/2);
fvalues = f(dsites);
kdTree = KDTreeSearcher(dsites);
[neighborIdx, ~] = knnsearch(kdTree, epoints, 'K', n);
xt = cell(N, 1);
yt = cell(N, 1);
for i = 1:N
    idx = neighborIdx(i, :);
    xt{i} = dsites(idx);
    yt{i} = fvalues(idx);
end
m_star = estimate_stencil_reg(xt, yt, dim, RBFscale);

fig = figure;
set(fig, 'Position', [700 200 800 400]);
set(fig, 'DefaultAxesFontName', 'Times New Roman');
set(fig, 'DefaultTextFontName', 'Times New Roman');
ax1 = subplot(2,1,1);
plot(epoints, f(epoints), '.', 'Color', [0 0.2 0.6], 'LineWidth', 1.5);
ylim([-2, 10]);
grid on;
ax2 = subplot(2,1,2);
plot(epoints, m_star, 'o', ...
    'Color', [0.85 0.33 0.10], ...
    'LineWidth', 1.5, ...
    'MarkerSize', 2.4);
ylim([0, 3.5]);
xlim([-1, 1]);
grid on;
yticks(0:0.5:3.5);
set(ax1, 'FontSize', 12);
set(ax2, 'FontSize', 12);
linkaxes([ax1, ax2], 'x');

%%
function reg_est = estimate_stencil_reg(xt, yt, dim, RBFscale)
%ESTIMATE_STENCIL_REG Estimate local regularity for one or more stencils.
    nu_vec1 = [3, 4];
    nu_vec2 = 0.1:0.01:3;
    max_nu = nu_vec2(end);
    if ~iscell(xt)
        xt = {xt};
        yt = {yt};
    else
        assert(iscell(yt), 'yt must also be a cell array.');
        assert(numel(xt) == numel(yt), ...
            'xt and yt must have the same number of stencils.');
    end
    nStencil = numel(xt);
    reg_est = max_nu * ones(nStencil, 1);
    slope = zeros(nStencil, 1);
    parfor i = 1:nStencil
        norms = Native_norm_mp(xt{i}, yt{i}, nu_vec1, dim, RBFscale);
        slope(i) = log10(norms(2)) - log10(norms(1));
    end
    x_ref = xt{1};
    n_ref = size(x_ref, 1);
    y_ref = ones(n_ref, 1);
    y_ref(randperm(n_ref, floor(n_ref/2))) = -1;   
    norms_ref = Native_norm_mp(x_ref, y_ref, nu_vec1, dim, RBFscale);
    slope_tol = log10(norms_ref(2)) - log10(norms_ref(1));
    sweep_idx = find(slope > 0.85*slope_tol);
    if isempty(sweep_idx)
        return
    end
    nSweep = numel(sweep_idx);
    sweepnorms_sub = nan(numel(nu_vec2), nSweep);
    parfor j = 1:nSweep
        i = sweep_idx(j);
        sweepnorms_sub(:, j) = Native_norm_mp(xt{i}, yt{i}, nu_vec2, dim, RBFscale);
    end
    ycurves = log10(sweepnorms_sub);
    [~, dy] = gradient(ycurves, 1, nu_vec2);
    [~, d2y] = gradient(dy, 1, nu_vec2);
    curv = d2y ./ (1 + dy.^2).^(3/2);
    [~, kk] = max(curv, [], 1);
    reg_vals = nu_vec2(kk).';
    reg_est(sweep_idx) = reg_vals;
    reg_est = reg_est + dim/2;
end

%%
function K = Matern_kernel_mp(DM,nu,dim,RBFscale)
    % Matern kernel matrix:
    % K(r) = 2^(1-nu-d/2)/Gamma(nu+d/2) * K_nu(eps*r) * (eps*r)^nu.
    if ~isa(DM, 'mp')
        DM = mp(DM);
    end
    if ~isa(nu, 'mp')
        nu = mp(num2str(nu, 17));
    end
    dim_mp = mp(num2str(dim, 17));
    if isa(RBFscale, 'mp')
        scale_mp = RBFscale;
    else
        scale_mp = mp(num2str(RBFscale, 17));
    end

    z = scale_mp .* DM;
    is_zero = (double(DM) == 0);
    z_safe = z;
    z_safe(is_zero) = mp(1);

    coeff = mp(2)^(mp(1) - nu - dim_mp/mp(2)) / gamma(nu + dim_mp/mp(2));
    K = coeff .* besselk(nu, z_safe) .* z_safe.^nu;

    % lim_{r->0} r^nu K_nu(r) = 2^(nu-1) Gamma(nu).
    K0 = mp(2)^(-dim_mp/mp(2)) * gamma(nu) / gamma(nu + dim_mp/mp(2));
    K(is_zero) = K0;
end

%%
function norms = Native_norm_mp(p, f, nu_vec, dim, RBFscale)
    % Compute the local template native norm for different values of nu.
    norms = nan(numel(nu_vec), 1);
    p = mp(p);
    f = mp(f(:));
    if all(double(f) == 0)
        norms(:) = 0;
        return
    end

    DM = DistanceMatrix(p, p);
    for j = 1:numel(nu_vec)
        nu = mp(num2str(nu_vec(j), 17));
        K = Matern_kernel_mp(DM, nu, dim, RBFscale);
        alpha = solve_mp_spd(K, f);
        norms(j) = double(sqrt(real(f.' * alpha)));
    end
end

%%
function [x, spacestr] = pickpoints(a,b,N,spaceopt)
%PICKPOINTS Create one-dimensional sample points.
    if nargin < 4
        spaceopt = 'even';
    end

    switch lower(spaceopt)
        case {'even', 'unif'}
            x = linspace(a,b,N).';
            spacestr = ' evenly spaced';
        case 'cheb'
            x = -0.5*(b-a)*cos(pi*(0:N-1)/(N-1)).' + 0.5*(b+a);
            spacestr = ' Chebyshev points';
        case {'halton', 'halt'}
            h = haltonset(1);
            xh = net(h, N);
            x = (b-a)*xh + a;
            spacestr = ' halton points';
        case 'rand'
            x = (b-a)*rand(N,1) + a;
            spacestr = ' random points';
        otherwise
            error('Unrecognized spaceopt=%s', spaceopt);
    end
end


%%
function alpha = solve_mp_spd(K, rhs)
%SOLVE_MP_SPD Solve a symmetric positive definite mp system robustly.
    try
        L = chol(K, 'lower');
        alpha = L' \ (L \ rhs);
    catch
        alpha = K \ rhs;
    end
end


%%
function DM = DistanceMatrix(dsites,ctrs)
  [M,s1] = size(dsites); [N,s2] = size(ctrs);
  if s1 ~= s2
        error('Point dimensions do not match.');
  end
  if isa(dsites, 'mp') || isa(ctrs, 'mp')
     DM = mp(zeros(M,N));
  else
     DM = zeros(M,N);
  end
  for d=1:s1
     [dr,cc] = ndgrid(dsites(:,d),ctrs(:,d));
     DM = DM + (dr-cc).^2;
  end
  DM = sqrt(DM);
end



