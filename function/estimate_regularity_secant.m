function reg_est = estimate_regularity_twopoint(xt, yt, dim, RBFscale, opts)
%ESTIMATE_REGULARITY_TWOPOINT Two-point tail estimate of local regularity.
%
%   reg_est = estimate_regularity_twopoint(xt, yt, dim, RBFscale)
%   estimates the local Sobolev regularity parameter nu for one stencil or
%   for a cell array of stencils.
%
%   The method samples log10(native norm / local L2 norm) at two high-order
%   values and intersects the secant line with zero. Prefer
%   opts.mTail = [m1, m2] and opts.smoothM when thinking in Sobolev order m.
%   opts.nuTail and opts.smoothNu are also supported.
%
%   The returned value is nu. If the caller wants m, use m = nu + dim/2.

    if nargin < 5
        opts = struct();
    end
    opts = fill_default_opts(opts, dim);

    if ~iscell(xt)
        xt = {xt};
        yt = {yt};
        outSize = [1, 1];
    else
        assert(iscell(yt), 'yt must also be a cell array.');
        assert(numel(xt) == numel(yt), ...
            'xt and yt must have the same number of stencils.');
        outSize = size(xt);
    end

    nStencil = numel(xt);
    reg_vec = opts.smoothNu * ones(nStencil, 1);
    tail_log_norms = nan(2, nStencil);
    tail_slope = zeros(nStencil, 1);

    if nStencil == 1
        [tail_log_norms(:, 1), tail_slope(1)] = local_tail_log_slope( ...
            xt{1}, yt{1}, dim, RBFscale, opts);
    else
        parfor i = 1:nStencil
            [tail_log_norms(:, i), tail_slope(i)] = local_tail_log_slope( ...
                xt{i}, yt{i}, dim, RBFscale, opts);
        end
    end

    if opts.useGate
        slope_tol = reference_tail_slope(xt{1}, dim, RBFscale, opts);
        slope_tol = opts.slopeFactor * slope_tol;
        candidate_idx = find(tail_slope > slope_tol);
    else
        candidate_idx = 1:nStencil;
    end
    if isempty(candidate_idx)
        reg_est = reshape(reg_vec, outSize);
        return
    end

    y1 = tail_log_norms(1, candidate_idx).';
    y2 = tail_log_norms(2, candidate_idx).';
    x1 = opts.nuTail(1);
    x2 = opts.nuTail(2);

    denom = y2 - y1;
    valid = isfinite(denom) & abs(denom) > eps;
    nu_hat = opts.smoothNu * ones(numel(candidate_idx), 1);
    nu_hat(valid) = x1 - y1(valid) .* (x2 - x1) ./ denom(valid);

    if opts.clampToRange
        nu_hat = min(max(nu_hat, opts.nuMin), opts.smoothNu);
    end

    reg_vec(candidate_idx) = nu_hat;
    reg_est = reshape(reg_vec, outSize);
end

function opts = fill_default_opts(opts, dim)
    if isfield(opts, 'mTail') && ~isempty(opts.mTail)
        opts.nuTail = opts.mTail - dim / 2;
    end
    opts = set_default(opts, 'nuTail', [3, 4]);
    opts = set_default(opts, 'nuMin', 0.1);
    opts = set_default(opts, 'slopeFactor', 0.5);
    opts = set_default(opts, 'useGate', true);
    opts = set_default(opts, 'clampToRange', false);

    if isfield(opts, 'smoothM') && ~isempty(opts.smoothM)
        opts.smoothNu = opts.smoothM - dim / 2;
    elseif isfield(opts, 'smoothNu') && ~isempty(opts.smoothNu)
        opts.smoothNu = opts.smoothNu;
    elseif isfield(opts, 'smoothReg') && ~isempty(opts.smoothReg)
        % Backward compatible alias. smoothReg is interpreted as nu.
        opts.smoothNu = opts.smoothReg;
    else
        opts.smoothNu = 3;
    end
    opts.smoothReg = opts.smoothNu;

    if numel(opts.nuTail) ~= 2 || any(~isfinite(opts.nuTail)) || ...
            opts.nuTail(2) <= opts.nuTail(1)
        error('opts.nuTail or opts.mTail must define two increasing finite values.');
    end
end

function opts = set_default(opts, name, value)
    if ~isfield(opts, name) || isempty(opts.(name))
        opts.(name) = value;
    end
end

function [y, slope] = local_tail_log_slope(x, f, dim, RBFscale, opts)
    norms = local_native_norm(x, f, opts.nuTail, dim, RBFscale);
    y = log10(norms(:)) - log10(local_l2_norm(x, f));
    slope = (y(2) - y(1)) / (opts.nuTail(2) - opts.nuTail(1));
end

function slope_tol = reference_tail_slope(x_ref, dim, RBFscale, opts)
    n_ref = size(x_ref, 1);
    y_ref = ones(n_ref, 1);
    y_ref(1:2:end) = -1;

    [~, slope_tol] = local_tail_log_slope( ...
        x_ref, y_ref, dim, RBFscale, opts);
end

function norms = local_native_norm(xt, yt, nu_vec, dim, RBFscale)
    local_ensure_mp();

    norms = nan(numel(nu_vec), 1);
    xt = mp(xt);
    yt = mp(yt(:));

    if all(double(yt) == 0)
        norms(:) = 0;
        return
    end

    DM = local_distance_matrix(xt, xt);
    for j = 1:numel(nu_vec)
        nu = mp(num2str(nu_vec(j), 17));
        K = local_matern_kernel_mp(DM, nu, dim, RBFscale);
        alpha = local_solve_mp_spd(K, yt);
        norms(j) = double(sqrt(real(yt.' * alpha)));
    end
end

function local_ensure_mp()
    if isempty(which('mp'))
        toolboxPath = fullfile(getenv('USERPROFILE'), ...
            'Documents', 'Multiprecision Computing Toolbox');
        if exist(fullfile(toolboxPath, 'mp.m'), 'file') == 2
            addpath(toolboxPath);
        end
    end

    if isempty(which('mp'))
        error('Multiprecision Computing Toolbox is required.');
    end
end

function DM = local_distance_matrix(dsites, ctrs)
    [M, s1] = size(dsites);
    [N, s2] = size(ctrs);
    if s1 ~= s2
        error('Point dimensions do not match.');
    end

    if isa(dsites, 'mp') || isa(ctrs, 'mp')
        DM = mp(zeros(M, N));
    else
        DM = zeros(M, N);
    end

    for d = 1:s1
        [dr, cc] = ndgrid(dsites(:, d), ctrs(:, d));
        DM = DM + (dr - cc).^2;
    end
    DM = sqrt(DM);
end

function K = local_matern_kernel_mp(DM, nu, dim, RBFscale)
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

    coeff = mp(2)^(mp(1) - nu - dim_mp / mp(2)) ...
        / gamma(nu + dim_mp / mp(2));
    K = coeff .* besselk(nu, z_safe) .* z_safe.^nu;

    K0 = mp(2)^(-dim_mp / mp(2)) ...
        * gamma(nu) / gamma(nu + dim_mp / mp(2));
    K(is_zero) = K0;
end

function alpha = local_solve_mp_spd(K, rhs)
    try
        L = chol(K, 'lower');
        alpha = L' \ (L \ rhs);
    catch
        alpha = K \ rhs;
    end
end

function nrm = local_l2_norm(x, y)
    x = double(x);
    y = double(y(:));

    if size(x, 1) > 1
        h_local = min(pdist(x));
    else
        h_local = 1;
    end

    nrm = sqrt(h_local) * norm(y, 2);
    nrm = max(nrm, realmin);
end
