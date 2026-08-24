clc; clear; close all;
%% Basic settings
f = @(x) (sin(2*pi*x)) .* (x > 0) + 0 .* (x <= 0 & x > -0.5) + 1 .* (x <= -0.5 & x >= -1);
L        = [-1, 1];
points   = sort(make_points(L(1), L(2), 51, 'even'));
points   = points(:);
nLoc     = 10;
RBFscale = 1;
nus      = (1:5) - 0.5;
neval    = 200;
%% Local RBF-FD approximations
intervals = {23:32, 8:17, 40:49};
numSeg    = numel(intervals);
PfAll     = cell(numSeg, 1);
epAll     = cell(numSeg, 1);
pAll      = cell(numSeg, 1);
rhsAll    = cell(numSeg, 1);
for k = 1:numSeg
    dsites    = points(intervals{k});
    rhs       = f(dsites);
    epoints   = make_points(dsites(1), dsites(end), neval, 'even');
    epoints   = epoints(:);
    PfAll{k}  = local_matern_interp(dsites, rhs, epoints, nLoc, nus, RBFscale);
    epAll{k}  = epoints;
    pAll{k}   = dsites;
    rhsAll{k} = rhs;
end
%% Figure layout
colors = [0,0,1;0,1,1;0,1,0;1,0.5,0;1,0,1;1,0,0];
fig = figure('Position', [100 200 800 360]);
ax  = axes('Parent', fig, 'Position', [0.27 0.12 0.46 0.82]);
hold(ax, 'on');
%% Main axes
nuCols     = [1, 3, 5];
lineStyles = {'-', '--', '-.'};
lineColors = colors([2, 4, 5], :);
legH       = gobjects(numel(nuCols), 1);
for i = 1:numel(nuCols)
    for k = 1:numSeg
        h = plot(ax, epAll{k}, PfAll{k}(:, nuCols(i)), lineStyles{i}, ...
            'LineWidth', 0.9, 'Color', lineColors(i, :));
        if k == 1
            legH(i) = h;
        else
            set(h, 'HandleVisibility', 'off');
        end
    end
end
normalIdx = [1:7, 18:22, 33:51];
h = plot(ax, points(normalIdx), f(points(normalIdx)), 'o');
set(h, 'Color', 'k', 'MarkerFaceColor', [0.25 0.25 0.25], ...
    'MarkerSize', 3, 'LineStyle', 'none');
plot_vertical_dots(ax, mean(points(12:13)), -1, 1);
plot_vertical_dots(ax, mean(points(27:28)), -1, sin(2*pi*mean(points(27:28))));
highlightIdx     = {8:17, 23:32, 40:49};
highlightMarkers = {'d', '^', 's'};
highlightSizes   = [3.5, 4, 4.1];
for k = 1:numSeg
    h = plot(ax, points(highlightIdx{k}), f(points(highlightIdx{k})), highlightMarkers{k});
    set(h, 'Color', 'k', 'MarkerFaceColor', [0 0 1], 'MarkerEdgeColor', [0 0 1], 'MarkerSize', highlightSizes(k), 'LineStyle', 'none');
end
xCross = [mean(points(12:13)), mean(points(27:28)), mean(points(44:45))];
for x = xCross
    plot(ax, x, -1, 'x', 'MarkerEdgeColor', 'r', 'MarkerSize', 10, 'LineWidth', 1.5);
end
ylim(ax, [-1, 1.5]);
xlim(ax, [-1.05, 1.05]);
box(ax, 'off');
legend(ax, legH, {'$m = 1$', '$m = 3$', '$m = 5$'}, 'Position', [0.62 0.79 0.1 0.14], 'Box', 'off', 'Interpreter', 'latex', 'FontName', 'Times New Roman', 'FontSize', 12);
ylabel(ax, '$f(x)$', 'Interpreter', 'latex', 'FontName', 'Times New Roman', 'FontSize', 14, 'FontWeight', 'bold');
xlabel(ax, '$x$', 'Interpreter', 'latex', 'FontName', 'Times New Roman', 'FontSize', 14, 'FontWeight', 'bold');
bracketY     = -1.0;
bracketPairs = [-0.72, -0.36; -0.12, 0.24; 0.56, 0.92];
for k = 1:size(bracketPairs, 1)
    text(ax, bracketPairs(k, 1), bracketY, '(', 'Color', 'r', 'FontSize', 16, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    text(ax, bracketPairs(k, 2), bracketY, ')', 'Color', 'r', 'FontSize', 16, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
end
%% Insets
subSeg       = [2, 1, 3];
subPositions = {[0.03 0.59 0.17 0.37], [0.77 0.50 0.18 0.48], [0.77 0.11 0.18 0.27]};
subXlims     = {[-0.7 -0.5], [-0.15 0.1], [0.65 0.86]};
subYlims     = {[0.9 1.15], [-0.1 0.5], [-1 -0.8]};
subMarkers   = {'d', '^', 's'};
subSizes     = [4, 4, 5.1];
rectPos      = {[-0.7 0.9 0.2 0.25], [-0.15 -0.1 0.25 0.6], [0.65 -1 0.21 0.2]};
arrowX       = {[0.35 0.20], [0.52 0.77], [0.69 0.77]};
arrowY       = {[0.82 0.95], [0.51 0.75], [0.15 0.25]};
for k = 1:numSeg
    seg = subSeg(k);
    axS = axes('Parent', fig, 'Position', subPositions{k});
    hold(axS, 'on');
    for i = numel(nuCols):-1:1
        plot(axS, epAll{seg}, PfAll{seg}(:, nuCols(i)), lineStyles{i}, 'LineWidth', 0.5, 'Color', lineColors(i, :));
    end
    h = plot(axS, pAll{seg}, rhsAll{seg}, subMarkers{k});
    set(h, 'Color', 'k', 'MarkerFaceColor', [0 0 1], 'MarkerEdgeColor', [0 0 1], 'MarkerSize', subSizes(k), 'LineStyle', 'none');
    xlim(axS, subXlims{k});
    ylim(axS, subYlims{k});
    box(axS, 'on');
    set(axS, 'FontSize', 9, 'XTickLabel', [], 'YTickLabel', []);
    rectangle(ax, 'Position', rectPos{k}, 'EdgeColor', [0.4 0.4 0.4], ...
        'LineStyle', '--', 'LineWidth', 1);
    annotation(fig, 'arrow', arrowX{k}, arrowY{k}, 'Color', [0 0 0], 'LineStyle', '-');
end
%% Export
% frame_file = fullfile(pwd, 'demo1d_split.png');
% exportgraphics(fig, frame_file, 'Resolution', 300);
%% Local functions
function Pf = local_matern_interp(dsites, rhs, epoints, nLoc, nus, RBFscale)
    dsites  = dsites(:);
    rhs     = rhs(:);
    epoints = epoints(:);
    nLoc    = min(nLoc, numel(dsites));
    grp       = nearest_indices_1d(dsites, epoints, nLoc);
    grp       = sort(grp, 2);
    [groups, ~, groupId] = unique(grp, 'rows');
    numGroups = size(groups, 1);
    Pf        = zeros(numel(epoints), numel(nus));
    for iNu = 1:numel(nus)
        nu = nus(iNu);
        for iGroup = 1:numGroups
            locIdx   = groups(iGroup, :).';
            locSites = dsites(locIdx);
            rows     = (groupId == iGroup);
            IM     = matern_kernel(locSites, locSites, nu, RBFscale);
            lambda = IM \ rhs(locIdx);
            EM     = matern_kernel(epoints(rows), locSites, nu, RBFscale);
            Pf(rows, iNu) = EM * lambda;
        end
    end
end
function K = matern_kernel(x, y, nu, scale)
    x = x(:);
    y = y(:).';
    r = sqrt(scale^2 .* (x - y).^2 + eps^2);
    z = sqrt(2*nu) .* r;
    K = (2^(1-nu) / gamma(nu)) .* besselk(nu, z) .* z.^nu;
end
function points = make_points(a, b, n, mode)
    if nargin < 4 || strcmpi(mode, 'even')
        points = linspace(a, b, n).';
        return;
    end
    error('Unsupported point mode: %s', mode);
end
function idx = nearest_indices_1d(sites, queries, k)
    sites   = sites(:).';
    queries = queries(:);
    dist    = abs(queries - sites);
    [~, idx] = sort(dist, 2, 'ascend');
    idx = idx(:, 1:k);
end
function plot_vertical_dots(ax, x, y0, y1)
    n  = 100;
    xs = x .* ones(n, 1);
    ys = linspace(y0, y1, n).';
    plot(ax, xs, ys, 'k.', 'MarkerSize', 1, 'HandleVisibility', 'off');
end
