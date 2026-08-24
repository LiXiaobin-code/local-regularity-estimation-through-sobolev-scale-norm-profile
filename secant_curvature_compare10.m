clc;
clear;
close all;

thisDir = fileparts(mfilename('fullpath'));
addpath(thisDir);

dim = 1;
L = [-0.5, 0.5];
RBFscale = 1;
mpDigits = 34;

toolboxPath = fullfile(getenv('USERPROFILE'), ...
    'Documents', 'Multiprecision Computing Toolbox');
if isempty(which('mp')) && exist(fullfile(toolboxPath, 'mp.m'), 'file') == 2
    addpath(toolboxPath);
end
if ~isempty(which('mp'))
    mp.Digits(mpDigits);
end

% Match the final comparison grid, retain odd n only, and discard n < 10.
% A symmetric odd grid on [-0.5, 0.5] always contains the kink x = 0.
nlist = unique(round(logspace(log10(5), log10(400), 40)));
nlist = nlist + (mod(nlist, 2) == 0);
nlist = unique(nlist);
nlist = nlist(nlist >= 11 & nlist <= 400);
hlist = (L(2) - L(1)) ./ (2 * (nlist - 1));

trueM = [1.5, 2.5];
caseLabels = {'$m_0=1.5$', '$m_0=2.5$'};

secantOpts = struct();
secantOpts.useGate = false;
secantOpts.mTail = [5.0, 5.5];
secantOpts.smoothM = 5.5;
secantOpts.clampToRange = false;

curvatureOpts = struct();
curvatureOpts.useGate = false;
curvatureOpts.useAdaptiveNu = true;
curvatureOpts.nuMin = 0.6;
curvatureOpts.nuMax = 5.5;
curvatureOpts.coarseStep = 0.20;
curvatureOpts.midStep = 0.04;
curvatureOpts.fineStep = 0.01;
curvatureOpts.midWindow = 0.20;
curvatureOpts.fineWindow = 0.06;
curvatureOpts.topK = 1;
curvatureOpts.minCenterSep = 0.30;
curvatureOpts.linearR2Tol = inf;

nCases = numel(trueM);
nGrids = numel(nlist);
totalTasks = nCases * nGrids;
mhatSecantVector = nan(totalTasks, 1);
mhatCurvatureVector = nan(totalTasks, 1);
timeSecantVector = nan(totalTasks, 1);
timeCurvatureVector = nan(totalTasks, 1);

% Pool startup, worker initialization, and one JIT/mp warm-up per worker
% happen before the measured calls and are never included in CPU timings.
pool = gcp('nocreate');
if isempty(pool)
    pool = parpool('local');
end
workerState = parallel.pool.Constant(@() initialize_worker( ...
    thisDir, toolboxPath, mpDigits, L, dim, RBFscale, ...
    secantOpts, curvatureOpts));

parfor taskIndex = 1:totalTasks
    if ~workerState.Value
        error('Parallel worker initialization failed.');
    end

    [s, k] = ind2sub([nCases, nGrids], taskIndex);
    n = nlist(k);
    x = linspace(L(1), L(2), n).';
    f = local_case_function(trueM(s), x);

    % Each elapsed value measures exactly one estimator call on one worker.
    % Queue time, point construction, and the other estimator are excluded.
    secantTimer = tic;
    nuSecant = estimate_regularity_secant( ...
        x, f, dim, RBFscale, secantOpts);
    secantElapsed = toc(secantTimer);

    curvatureTimer = tic;
    nuCurvature = estimate_regularity_curvature( ...
        x, f, dim, RBFscale, curvatureOpts);
    curvatureElapsed = toc(curvatureTimer);

    mhatSecantVector(taskIndex) = nuSecant + dim / 2;
    mhatCurvatureVector(taskIndex) = nuCurvature + dim / 2;
    timeSecantVector(taskIndex) = secantElapsed;
    timeCurvatureVector(taskIndex) = curvatureElapsed;
end

delete(workerState);
mhatSecant = reshape(mhatSecantVector, nCases, nGrids);
mhatCurvature = reshape(mhatCurvatureVector, nCases, nGrids);
timeSecant = reshape(timeSecantVector, nCases, nGrids);
timeCurvature = reshape(timeCurvatureVector, nCases, nGrids);

for s = 1:nCases
    for k = 1:nGrids
        fprintf(['%s: %2d/%2d, n=%3d, h=%.4e, secant=%.6f (%.3f s), ' ...
            'curvature=%.6f (%.3f s)\n'], ...
            caseLabels{s}, k, nGrids, nlist(k), hlist(k), ...
            mhatSecant(s, k), timeSecant(s, k), ...
            mhatCurvature(s, k), timeCurvature(s, k));
    end
end


plot_comparison_figure(hlist, mhatSecant, mhatCurvature, ...
    timeSecant, timeCurvature, trueM, caseLabels);


function ready = initialize_worker(thisDir, toolboxPath, mpDigits, L, ...
        dim, RBFscale, secantOpts, curvatureOpts)
    addpath(thisDir);
    if isempty(which('mp')) && exist(fullfile(toolboxPath, 'mp.m'), 'file') == 2
        addpath(toolboxPath);
    end
    if ~isempty(which('mp'))
        mp.Digits(mpDigits);
    end

    % Warm up both measured paths once on every process worker. This keeps
    % JIT and multiprecision setup out of the per-grid timings.
    xWarm = linspace(L(1), L(2), 11).';
    fWarm = max(xWarm, 0);
    estimate_regularity_twopoint(xWarm, fWarm, dim, RBFscale, secantOpts);
    estimate_regularity_curvature(xWarm, fWarm, dim, RBFscale, curvatureOpts);
    ready = true;
end

function f = local_case_function(m0, x)
    if m0 == 1.5
        f = max(x, 0);
    elseif m0 == 2.5
        f = max(x, 0).^2 / 2;
    else
        error('Unsupported target regularity m0 = %.16g.', m0);
    end
end

function plot_comparison_figure(h, mhatSecant, mhatCurvature, ...
    timeSecant, timeCurvature, trueM, caseLabels)
    colors = [0.20, 0.45, 0.90; 0.90, 0.35, 0.20];

    fig = figure('Color', 'w', 'Units', 'inches', ...
        'Position', [0.5, 0.5, 13.0, 4.25]);
    layout = tiledlayout(fig, 1, 3, ...
        'TileSpacing', 'compact', 'Padding', 'compact');

    ax1 = nexttile(layout, 1);
    plot_estimate_panel(ax1, h, mhatSecant, trueM, caseLabels, colors, ...
        '\textrm{(a) Secant method}');

    ax2 = nexttile(layout, 2);
    plot_estimate_panel(ax2, h, mhatCurvature, trueM, caseLabels, colors, ...
        '\textrm{(b) Curvature}');

    ax3 = nexttile(layout, 3);
    yscale('log');
    hold(ax3, 'on');
    for s = 1:2
        loglog(ax3, h, timeSecant(s, :), '--', ...
            'LineWidth', 1.45, 'Color', colors(s, :), ...
            'DisplayName', sprintf('secant method, %s', caseLabels{s}));
        loglog(ax3, h, timeCurvature(s, :), '-', ...
            'LineWidth', 1.45, 'Color', colors(s, :), ...
            'DisplayName', sprintf('curvature, %s', caseLabels{s}));
    end
    style_x_axis(ax3);
    ylabel(ax3, 'CPU time (s)', 'Interpreter', 'latex');
    xlabel(ax3, {'$h$', '\textrm{(c) CPU time}'}, 'Interpreter', 'latex');
    legend3 = legend(ax3, 'Location', 'northwest', 'Interpreter', 'latex');
    legend3.Box = 'off';
    legend3.FontSize = 8.5;

    % exportgraphics(fig, outPng, 'Resolution', 300);
end

function plot_estimate_panel(ax, h, estimates, trueM, caseLabels, ...
        colors, panelLabel)
    hold(ax, 'on');
    for s = 1:2
        semilogx(ax, h, estimates(s, :), 'o-', ...
            'LineWidth', 1.25, 'MarkerSize', 4.1, ...
            'MarkerFaceColor', colors(s, :), ...
            'MarkerEdgeColor', colors(s, :), ...
            'Color', colors(s, :), ...
            'DisplayName', caseLabels{s});
        yline(ax, trueM(s), '--', 'LineWidth', 1.35, ...
            'Color', colors(s, :), 'HandleVisibility', 'off');
    end
    style_x_axis(ax);
    ylim(ax, [1, 4]);
    yticks(ax, 1:0.5:4);
    ylabel(ax, '$\widehat{m}_0$', 'Interpreter', 'latex');
    xlabel(ax, {'$h$', panelLabel}, 'Interpreter', 'latex');
    estimateLegend = legend(ax, 'Location', 'northeast', ...
        'Interpreter', 'latex');
    estimateLegend.Box = 'off';
    estimateLegend.FontSize = 9;
end

function style_x_axis(ax)
    set(ax, 'XScale', 'log', 'XDir', 'reverse', ...
        'XLim', [1e-3, 1e-1], ...
        'FontName', 'Times New Roman', 'FontSize', 9.5, ...
        'LineWidth', 0.7, 'Box', 'on');
    grid(ax, 'on');
    ax.XMinorGrid = 'on';
    ax.YMinorGrid = 'on';
    ax.GridAlpha = 0.18;
    ax.MinorGridAlpha = 0.08;
end
