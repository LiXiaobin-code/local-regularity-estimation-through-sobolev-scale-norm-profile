function reg_est = estimate_regularity_curvature(xt, yt, dim, RBFscale, opts)
%ESTIMATE_REGULARITY_CURVATURE Curvature estimate of local regularity.
%
%   reg_est = estimate_regularity_curvature(xt, yt, dim, RBFscale)
%   estimates the local Sobolev regularity parameter nu for one stencil or
%   for a cell array of stencils.
%
%   By default, opts.useAdaptiveNu = true and the curvature maximum is
%   located by a coarse-to-fine adaptive search. Set
%   opts.useAdaptiveNu = false to use a fixed nu grid instead.
%
%   Algorithm:
%     1. Use a cheap high-nu gate to skip nearly smooth stencils.
%     2. For active stencils, locate the maximum curvature of
%        log10(native norm) over nu.
%
%   The returned value is nu. If the caller wants m, use m = nu + dim/2.

    if nargin < 5
        opts = struct();
    end
    opts = fill_default_opts(opts);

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

    if opts.useGate
        rtol = reference_gate_slope(xt{1}, dim, RBFscale, opts);
        rtol = opts.gateSlopeFactor * rtol;
    else
        rtol = -inf;
    end

    nStencil = numel(xt);
    reg_vec = opts.smoothReg * ones(nStencil, 1);

    if nStencil == 1
        reg_vec(1) = estimate_one_stencil_reg( ...
            xt{1}, yt{1}, dim, RBFscale, opts, rtol);
    else
        parfor i = 1:nStencil
            reg_vec(i) = estimate_one_stencil_reg( ...
                xt{i}, yt{i}, dim, RBFscale, opts, rtol);
        end
    end

    reg_est = reshape(reg_vec, outSize);
end

function opts = fill_default_opts(opts)
    opts = set_default(opts, 'gateNu', [4, 4.1]);
    opts = set_default(opts, 'gateSlopeFactor', 0.6);

    opts = set_default(opts, 'nuMin', 0.1);
    opts = set_default(opts, 'nuMax', 3.0);
    opts = set_default(opts, 'nuGrid', opts.nuMin:0.025:opts.nuMax);
    opts = set_default(opts, 'smoothReg', 3.5);
    opts = set_default(opts, 'linearR2Tol', 0.995);
    opts = set_default(opts, 'scoreMode', 'curvature');

    opts = set_default(opts, 'useGate', true);
    opts = set_default(opts, 'useAdaptiveNu', true);
    opts = set_default(opts, 'coarseStep', 0.20);
    opts = set_default(opts, 'midStep', 0.04);
    opts = set_default(opts, 'fineStep', 0.01);
    opts = set_default(opts, 'midWindow', 0.20);
    opts = set_default(opts, 'fineWindow', 0.06);
    opts = set_default(opts, 'topK', 1);
    opts = set_default(opts, 'minCenterSep', 0.30);
end

function opts = set_default(opts, name, value)
    if ~isfield(opts, name) || isempty(opts.(name))
        opts.(name) = value;
    end
end

function rtol = reference_gate_slope(x_ref, dim, RBFscale, opts)
    n_ref = size(x_ref, 1);
    half_n = floor(n_ref / 2);
    y_ref = ones(n_ref, 1);
    y_ref(1:half_n) = -1;

    norms_ref = local_native_norm(x_ref, y_ref, opts.gateNu, dim, RBFscale);
    rtol = (log10(norms_ref(2)) - log10(norms_ref(1))) ...
        / (opts.gateNu(2) - opts.gateNu(1));
end

function reg_i = estimate_one_stencil_reg(xt, yt, dim, RBFscale, opts, rtol)
    reg_i = opts.smoothReg;

    yt = yt(:);
    if all(double(yt) == 0)
        return
    end

    if opts.useGate
        gateNorms = local_native_norm(xt, yt, opts.gateNu, dim, RBFscale);
        gateSlope = double((log10(gateNorms(2)) - log10(gateNorms(1))) ...
            / (opts.gateNu(2) - opts.gateNu(1)));

        if ~isfinite(gateSlope) || gateSlope <= rtol
            return
        end
    end

    if opts.useAdaptiveNu
        reg_i = adaptive_curvature_reg(xt, yt, dim, RBFscale, opts);
    else
        reg_i = fixed_grid_curvature_reg(xt, yt, dim, RBFscale, opts);
    end
end

function reg_i = fixed_grid_curvature_reg(xt, yt, dim, RBFscale, opts)
    nuGrid = unique(round(opts.nuGrid(:).' * 1e12) / 1e12);
    nuGrid = nuGrid(nuGrid >= opts.nuMin & nuGrid <= opts.nuMax);
    if numel(nuGrid) < 3
        error('opts.nuGrid must contain at least three values in [nuMin, nuMax].');
    end

    norms = local_native_norm(xt, yt, nuGrid, dim, RBFscale);
    y = log10(norms(:)).';
    score = score_curve(nuGrid, y, opts);
    score(1) = -inf;
    score(end) = -inf;
    [~, idx] = max(score);
    reg_i = nuGrid(idx);

    if linear_r2(nuGrid, y) > opts.linearR2Tol
        reg_i = opts.nuMin;
    end
end

function reg_i = adaptive_curvature_reg(xt, yt, dim, RBFscale, opts)
    cache_nu = [];
    cache_log_norm = [];

    nuCoarse = opts.nuMin:opts.coarseStep:opts.nuMax;
    if nuCoarse(end) < opts.nuMax
        nuCoarse(end + 1) = opts.nuMax;
    end

    [yCoarse, cache_nu, cache_log_norm] = eval_log_norms( ...
        nuCoarse, xt, yt, dim, RBFscale, cache_nu, cache_log_norm);
    curvCoarse = score_curve(nuCoarse, yCoarse, opts);
    centers = select_separated_centers( ...
        nuCoarse, curvCoarse, opts.topK, opts.minCenterSep);

    bestMid = empty_candidate();
    for j = 1:numel(centers)
        nuMid = local_grid( ...
            centers(j), opts.midWindow, opts.midStep, opts.nuMin, opts.nuMax);
        [yMid, cache_nu, cache_log_norm] = eval_log_norms( ...
            nuMid, xt, yt, dim, RBFscale, cache_nu, cache_log_norm);
        candidate = summarize_candidate(nuMid, yMid, opts);
        if candidate.maxCurvature > bestMid.maxCurvature
            bestMid = candidate;
        end
    end

    if ~isfinite(bestMid.nuHat)
        reg_i = opts.smoothReg;
        return
    end

    nuFine = local_grid( ...
        bestMid.nuHat, opts.fineWindow, opts.fineStep, opts.nuMin, opts.nuMax);
    [yFine, cache_nu, cache_log_norm] = eval_log_norms( ...
        nuFine, xt, yt, dim, RBFscale, cache_nu, cache_log_norm);
    fineCandidate = summarize_candidate(nuFine, yFine, opts);
    reg_i = fineCandidate.nuHat;

    [nuAll, order] = sort(cache_nu);
    yAll = cache_log_norm(order);
    if linear_r2(nuAll, yAll) > opts.linearR2Tol
        reg_i = opts.nuMin;
    end
end

function candidate = empty_candidate()
    candidate = struct('nu', [], 'logNorm', [], 'curvature', [], ...
        'nuHat', NaN, 'maxCurvature', -inf);
end

function candidate = summarize_candidate(nu, y, opts)
    curv = score_curve(nu, y, opts);
    curv(1) = -inf;
    curv(end) = -inf;
    [maxCurv, idx] = max(curv);

    candidate = struct();
    candidate.nu = nu;
    candidate.logNorm = y;
    candidate.curvature = curv;
    candidate.nuHat = nu(idx);
    candidate.maxCurvature = maxCurv;
end

function centers = select_separated_centers(nu, curv, topK, minSep)
    curv = curv(:).';
    curv(1) = -inf;
    curv(end) = -inf;
    [~, order] = sort(curv, 'descend');

    centers = [];
    for idx = order
        if ~isfinite(curv(idx))
            continue
        end
        if isempty(centers) || all(abs(nu(idx) - centers) >= minSep)
            centers(end + 1) = nu(idx); %#ok<AGROW>
        end
        if numel(centers) >= topK
            break
        end
    end
end

function nu = local_grid(center, halfWidth, step, nuMin, nuMax)
    lo = max(nuMin, center - halfWidth);
    hi = min(nuMax, center + halfWidth);
    nu = lo:step:hi;
    if nu(end) < hi
        nu(end + 1) = hi;
    end
    nu = unique(round(nu * 1e12) / 1e12);
end

function [y, cache_nu, cache_log_norm] = eval_log_norms( ...
        nu, xt, yt, dim, RBFscale, cache_nu, cache_log_norm)

    nu = round(nu(:).' * 1e12) / 1e12;
    y = nan(size(nu));
    missing = false(size(nu));

    for j = 1:numel(nu)
        idx = find(abs(cache_nu - nu(j)) < 1e-12, 1);
        if isempty(idx)
            missing(j) = true;
        else
            y(j) = cache_log_norm(idx);
        end
    end

    if any(missing)
        nuMissing = nu(missing);
        normsMissing = local_native_norm(xt, yt, nuMissing, dim, RBFscale);
        logMissing = log10(normsMissing(:)).';

        cache_nu = [cache_nu, nuMissing]; %#ok<AGROW>
        cache_log_norm = [cache_log_norm, logMissing]; %#ok<AGROW>
        y(missing) = logMissing;
    end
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

function curv = discrete_curvature(nu, y)
    nu = nu(:);
    y = y(:);
    if numel(nu) < 3
        curv = zeros(size(nu));
        return
    end
    dy = gradient(y, nu);
    d2y = gradient(dy, nu);
    curv = d2y ./ (1 + dy.^2).^(3/2);
end

function score = score_curve(nu, y, opts)
    switch lower(opts.scoreMode)
        case {'curvature', 'normalizedcurvature'}
            score = discrete_curvature(nu, y);
        case {'secondderivative', 'd2', 'd2y'}
            [~, score] = first_second_derivative(nu, y);
        otherwise
            error('Unknown opts.scoreMode: %s', opts.scoreMode);
    end
end

function [dy, d2y] = first_second_derivative(nu, y)
    nu = nu(:);
    y = y(:);
    if numel(nu) < 3
        dy = zeros(size(nu));
        d2y = zeros(size(nu));
        return
    end
    dy = gradient(y, nu);
    d2y = gradient(dy, nu);
end

function r2 = linear_r2(nu, y)
    nu = nu(:);
    y = y(:);
    X = [nu, ones(size(nu))];
    p = X \ y;
    yfit = X * p;
    denom = sum((y - mean(y)).^2);

    if denom > 0
        r2 = 1 - sum((y - yfit).^2) / denom;
    else
        r2 = 1;
    end
end
