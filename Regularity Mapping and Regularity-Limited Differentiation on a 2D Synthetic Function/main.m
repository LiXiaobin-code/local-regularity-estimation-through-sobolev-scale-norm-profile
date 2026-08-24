%% Example 3
% Run this file directly. It opens 12 separate figures and does not save them.
clear; clc; close all;

root = fileparts(mfilename('fullpath'));
data_folder = fullfile(root, 'data');

n = 400;
knn_number = 50;
o0 = 1.5;

% The two switches are normally false because the RBF-FD calculation is slow.
% Set them to true only when the numerical results need to be calculated again.
recalculate_regularity = false;
recalculate_rbffd = false;

[xx, yy] = meshgrid(linspace(0, 6, n));
epoints = [xx(:), yy(:)];

load(fullfile(data_folder, 'native_norms1.mat'), ...
    'native_norm0', 'native_norm1', 'native_norm2');

%% Regularity calculation
if recalculate_regularity
    dsites = halton_2d(n^2, 0, 6);
    kdTree = KDTreeSearcher(dsites);
    [neighborIdx, ~] = knnsearch(kdTree, epoints, 'K', knn_number);

    native_norm = [native_norm1, native_norm2] ./ native_norm0;
    m = [5, 5.1];
    y_fit = log10(native_norm);
    slope = (y_fit(:, 2) - y_fit(:, 1)) / (m(2) - m(1));
    b = y_fit(:, 1) - slope * m(1);
    regularity = -b ./ slope;

    q = 0.7 / sqrt(knn_number);
    sigma = log10(1 + (pi / q)^2) / 2;
    smooth_idx = slope <= 0.55 * sigma;
    regularity(smooth_idx) = 5;
    regularity(~isfinite(regularity)) = 5;

    [regularity_shift, regularity_by_order, row_by_order] = ...
        shift_regularity(epoints, smooth_idx, kdTree, neighborIdx, regularity, o0);
else
    load(fullfile(data_folder, 'regularity_results.mat'), ...
        'regularity', 'regularity_shift', 'slope', 'info');
    regularity_by_order = info.regularity_by_order;
    row_by_order = info.row_by_order;
    q = 0.7 / sqrt(knn_number);
    sigma = log10(1 + (pi / q)^2) / 2;
    smooth_idx = slope <= 0.55 * sigma;
end

% The three derivative orders use three different shifted templates.
outlier_idx = find(~smooth_idx);
mask_by_order = false(size(epoints, 1), 3);
for i = 1:3
    label_i = regularity_label(regularity_by_order(:, i), o0);
    mask_by_order(outlier_idx, i) = label_i < i;
end

%% RBF-FD calculation
if recalculate_rbffd
    if ~exist('neighborIdx', 'var')
        dsites = halton_2d(n^2, 0, 6);
        kdTree = KDTreeSearcher(dsites);
        [neighborIdx, ~] = knnsearch(kdTree, epoints, 'K', knn_number);
    end

    addpath(fullfile(root, 'cpp'));
    fvalues = composite_features_2d(dsites(:, 1), dsites(:, 2));
    Pf = rbf_App_mex(epoints, dsites, fvalues, neighborIdx, 'ms', 5, 6);

    column = [1, 2, 4];
    rbf_shift_by_order = Pf(:, column);
    for i = 1:3
        rows = row_by_order(:, i);
        valid = isfinite(rows);
        use_shift = outlier_idx(valid);
        neighborIdx_shift = neighborIdx(rows(valid), :);
        temp = rbf_App_mex(epoints(use_shift, :), dsites, fvalues, ...
            neighborIdx_shift, 'ms', 5, 6);
        rbf_shift_by_order(use_shift, i) = temp(:, column(i));
    end
else
    load(fullfile(data_folder, 'rbf_results.mat'), ...
        'rbf_direct', 'rbf_shift_by_order');
    Pf = rbf_direct;
end

exact = [composite_features_2d(epoints(:, 1), epoints(:, 2)), ...
         composite_features_2d_dx(epoints(:, 1), epoints(:, 2)), ...
         composite_features_2d_dy(epoints(:, 1), epoints(:, 2)), ...
         composite_features_2d_lap(epoints(:, 1), epoints(:, 2))];

%% 1. Native norm
fig = figure('Name', 'Native norm', 'NumberTitle', 'off', ...
    'Color', 'w', 'Position', [80, 180, 430, 400]);
ax = axes(fig);
native_norm_map = reshape(log10(native_norm1), n, n);
imagesc(ax, [0, 6], [0, 6], native_norm_map);
set(ax, 'YDir', 'normal');
colormap(ax, jet(256));
clim(ax, [0, 6]);
axis(ax, 'equal'); axis(ax, 'off');
ax.Position = [0.00, 0.02, 0.89, 0.95];
cb = colorbar(ax, 'Position', [0.895, 0.024, 0.04, 0.94]);
cb.Ticks = 0:6;
cb.TickLabelInterpreter = 'latex';
cb.TickLabels = arrayfun(@(k) sprintf('$10^{%d}$', k), 0:6, ...
    'UniformOutput', false);
cb.FontName = 'Times New Roman';
drawnow;

%% 2. Regularity without stencil shift
fig = figure('Name', 'Regularity without stencil shift', 'NumberTitle', 'off', ...
    'Color', 'w', 'Position', [120, 150, 430, 400]);
ax = axes(fig);
scatter(ax, epoints(:, 1), epoints(:, 2), 0.8, regularity, ...
    'filled', 'MarkerEdgeColor', 'none');
colormap(ax, jet(256));
clim(ax, [0, 5]);
axis(ax, 'equal'); axis(ax, 'off');
ax.Position = [0.00, 0.02, 0.89, 0.95];
cb = colorbar(ax, 'Position', [0.895, 0.024, 0.04, 0.94]);
cb.Ticks = 0:5;
cb.FontName = 'Times New Roman';
drawnow;

%% 3. Regularity with stencil shift
fig = figure('Name', 'Regularity with stencil shift', 'NumberTitle', 'off', ...
    'Color', 'w', 'Position', [160, 120, 430, 400]);
ax = axes(fig);
scatter(ax, epoints(:, 1), epoints(:, 2), 0.8, regularity_shift, ...
    'filled', 'MarkerEdgeColor', 'none');
colormap(ax, jet(256));
clim(ax, [0, 5]);
axis(ax, 'equal'); axis(ax, 'off');
ax.Position = [0.00, 0.02, 0.89, 0.95];
cb = colorbar(ax, 'Position', [0.895, 0.024, 0.04, 0.94]);
cb.Ticks = 0:5;
cb.FontName = 'Times New Roman';
drawnow;

%% 4-6. Reliability regions, |alpha| = 2, 1, 0
order_cut = [3, 2, 1];
figure_name = {'Reliability alpha 2', 'Reliability alpha 1', 'Reliability alpha 0'};

for i = 1:3
    fig = figure('Name', figure_name{i}, 'NumberTitle', 'off', ...
        'Color', [0.8, 0.8, 0.8], 'Position', [200 + 40*i, 90, 430, 400]);
    ax = axes(fig);
    ax.Color = [0.8, 0.8, 0.8];
    hold(ax, 'on');
    idx = mask_by_order(:, order_cut(i));
    scatter(ax, epoints(idx, 1), epoints(idx, 2), 1.2, 'k', ...
        'filled', 'MarkerEdgeColor', 'none');
    axis(ax, 'equal'); axis(ax, 'off');
    xlim(ax, [0, 6]); ylim(ax, [0, 6]);
    ax.Position = [0.04, 0.02, 0.92, 0.95];
    drawnow;
end

%% 7-12. Direct and regularity-aware RBF-FD errors
column = [1, 2, 4];
color_low = [-10, -8, -6];
column_name = {'f', 'Dx f', 'Laplacian f'};

for row = 1:2
    if row == 1
        row_name = 'direct RBF-FD';
    else
        row_name = 'regularity-aware RBF-FD';
    end

    for i = 1:3
        fig = figure('Name', [row_name, ' - ', column_name{i}], ...
            'NumberTitle', 'off', 'Color', 'w', ...
            'Position', [320 + 35*(3*(row-1)+i), 60, 500, 500]);
        ax = axes(fig);

        if row == 1
            err = abs(Pf(:, column(i)) - exact(:, column(i)));
            mask = false(size(err));
        else
            err = abs(rbf_shift_by_order(:, i) - exact(:, column(i)));
            mask = mask_by_order(:, i);
        end
        err = log10(max(err, realmin('double')));
        err(mask) = NaN;

        err = reshape(err, n, n);
        h = imagesc(ax, [0, 6], [0, 6], err);
        h.AlphaData = ~isnan(err);
        ax.Color = 'w';
        set(ax, 'YDir', 'normal', 'FontName', 'Times New Roman', 'FontSize', 10);
        axis(ax, 'equal'); axis(ax, 'tight');
        xlim(ax, [0, 6]); ylim(ax, [0, 6]);
        xticks(ax, 0:6); yticks(ax, 0:6);
        colormap(ax, jet(256));
        clim(ax, [color_low(i), 0]);

        cb = colorbar(ax);
        cb.Ticks = color_low(i):2:0;
        cb.TickLabels = arrayfun(@(k) sprintf('10^{%d}', k), cb.Ticks, ...
            'UniformOutput', false);
        cb.FontName = 'Times New Roman';

        if i == 1
            ylabel(ax, row_name, 'FontName', 'Times New Roman');
        end
        drawnow;
    end
end



%% Functions used by this script
function P = halton_2d(N, a, b)
x = zeros(N, 1);
y = zeros(N, 1);
for i = 1:N
    x(i) = halton_number(i, 2);
    y(i) = halton_number(i, 3);
end
P = [a + (b-a)*x, a + (b-a)*y];
end

function h = halton_number(index, base)
h = 0;
f = 1/base;
while index > 0
    h = h + f*mod(index, base);
    index = floor(index/base);
    f = f/base;
end
end

function label = regularity_label(s, o0)
label = 5*ones(size(s));
label(s < o0) = 0;
label(s >= o0 & s < o0+1) = 1;
label(s >= o0+1 & s < o0+2) = 2;
label(s >= o0+2 & s < o0+3) = 3;
label(s >= o0+3) = 4;
end

function [s_shift, regularity_by_order, row_by_order] = ...
        shift_regularity(epoints, smooth_idx, kdTree, neighborIdx, s, o0)
outlier_idx = find(~smooth_idx);
outliers = epoints(outlier_idx, :);
K_list = [5, 9, 16];
order_list = [1, 2, 3];
num_outliers = length(outlier_idx);

num_rows = size(neighborIdx, 1);
row_index = repmat((1:num_rows)', 1, size(neighborIdx, 2));
S = sparse(row_index(:), neighborIdx(:), true, num_rows, max(neighborIdx(:)));

s_all = nan(num_outliers, 3);
row_all = nan(num_outliers, 3);
inside = false(num_outliers, 3);

for j = 1:3
    convexIdx = knnsearch(kdTree, outliers, 'K', K_list(j));
    parfor i = 1:num_outliers
        mask = S(:, convexIdx(i, 1));
        for k = 2:K_list(j)
            mask = mask & S(:, convexIdx(i, k));
        end
        rows = find(mask);
        if ~isempty(rows)
            [s_all(i, j), max_index] = max(s(rows));
            row_all(i, j) = rows(max_index);
        end
    end
    inside(:, j) = regularity_label(s_all(:, j), o0) < order_list(j);
end

s_shift = s;

for i = 1:num_outliers
    if inside(i, 1)
        j = 1;
    elseif inside(i, 2)
        j = 2;
    elseif inside(i, 3)
        j = 3;
    else
        j = 3;
    end

    s_shift(outlier_idx(i)) = s_all(i, j);
end

regularity_by_order = s_all;
row_by_order = row_all;
end

function z = composite_features_2d(x, y)
z1 = 0.01*sin(4*pi*x).*cos(4*pi*(y+0.25));

z2 = zeros(size(x));
idx = x >= 0.5 & x <= 3.5 & y >= 1 & y <= 3.5;
z2(idx) = 0.2*(x(idx)-0.5);

z3 = zeros(size(x));
d = abs(x-sin(y)-4.5);
idx = d <= 0.3;
z3(idx) = 0.4*(1-d(idx)/0.3);

z4 = zeros(size(x));
dx = x-1.5; dy = y-4.5;
r = hypot(dx, dy);
idx = abs(dx) <= 1 & abs(dy) <= 1 & r <= 0.5;
z4(idx) = 1-r(idx)/0.5;

z5 = exp(-hypot(x-4.5, y-2)/0.5);

z6 = zeros(size(x));
r = hypot(x-3.5, y-3.5);
idx = x >= 2.5 & x <= 4.5 & y >= 2.5 & y <= 4.5 & r <= 1;
z6(idx) = 0.5*sin(20*r(idx))./(1+3*r(idx));

z7 = zeros(size(x));
idx = x >= 0.5 & x <= 5.5 & y >= 0.5 & y <= 5.5;
z7(idx) = 0.25;

z = z1+z2+z3+z4+z5+z6+z7;
end

function z = composite_features_2d_dx(x, y)
z1 = 0.04*pi*cos(4*pi*x).*cos(4*pi*(y+0.25));

z2 = zeros(size(x));
idx = x >= 0.5 & x <= 3.5 & y >= 1 & y <= 3.5;
z2(idx) = 0.2;

z3 = zeros(size(x));
u = x-sin(y)-4.5;
idx = abs(u) <= 0.3;
z3(idx) = -0.4/0.3*sign(u(idx));

z4 = zeros(size(x));
dx = x-1.5; dy = y-4.5; r = hypot(dx, dy);
idx = abs(dx) <= 1 & abs(dy) <= 1 & r <= 0.5;
z4(idx) = -2*dx(idx)./r(idx);

z5 = zeros(size(x));
r = hypot(x-4.5, y-2);
idx = x >= 0 & x <= 6 & y >= 0 & y <= 6;
z5(idx) = -(x(idx)-4.5)./(0.5*r(idx)).*exp(-r(idx)/0.5);

z6 = zeros(size(x));
dx = x-3.5; dy = y-3.5; r = hypot(dx, dy);
idx = x >= 2.5 & x <= 4.5 & y >= 2.5 & y <= 4.5 & r <= 1;
rp = r(idx);
fp = 0.5*(20*cos(20*rp).*(1+3*rp)-3*sin(20*rp))./(1+3*rp).^2;
z6(idx) = dx(idx)./rp.*fp;

z = z1+z2+z3+z4+z5+z6;
end

function z = composite_features_2d_dy(x, y)
z1 = -0.04*pi*sin(4*pi*x).*sin(4*pi*(y+0.25));

z3 = zeros(size(x));
u = x-sin(y)-4.5;
idx = abs(u) <= 0.3;
z3(idx) = 0.4/0.3*sign(u(idx)).*cos(y(idx));

z4 = zeros(size(x));
dx = x-1.5; dy = y-4.5; r = hypot(dx, dy);
idx = abs(dx) <= 1 & abs(dy) <= 1 & r <= 0.5;
z4(idx) = -2*dy(idx)./r(idx);

z5 = zeros(size(x));
r = hypot(x-4.5, y-2);
idx = x >= 0 & x <= 6 & y >= 0 & y <= 6;
z5(idx) = -(y(idx)-2)./(0.5*r(idx)).*exp(-r(idx)/0.5);

z6 = zeros(size(x));
dx = x-3.5; dy = y-3.5; r = hypot(dx, dy);
idx = x >= 2.5 & x <= 4.5 & y >= 2.5 & y <= 4.5 & r <= 1;
rp = r(idx);
fp = 0.5*(20*cos(20*rp).*(1+3*rp)-3*sin(20*rp))./(1+3*rp).^2;
z6(idx) = dy(idx)./rp.*fp;

z = z1+z3+z4+z5+z6;
end

function z = composite_features_2d_lap(x, y)
z1 = -0.32*pi^2*sin(4*pi*x).*cos(4*pi*(y+0.25));

z3 = zeros(size(x));
u = x-sin(y)-4.5;
idx = abs(u) <= 0.3;
z3(idx) = -0.4/0.3*sign(u(idx)).*sin(y(idx));

z4 = zeros(size(x));
r = hypot(x-1.5, y-4.5);
idx = abs(x-1.5) <= 1 & abs(y-4.5) <= 1 & r <= 0.5;
z4(idx) = -1./(0.5*r(idx));

z5 = zeros(size(x));
r = hypot(x-4.5, y-2);
idx = x >= 0 & x <= 6 & y >= 0 & y <= 6;
z5(idx) = exp(-r(idx)/0.5).*(4-1./(0.5*r(idx)));

z6 = zeros(size(x));
r = hypot(x-3.5, y-3.5);
idx = x >= 2.5 & x <= 4.5 & y >= 2.5 & y <= 4.5 & r <= 1;
rp = r(idx);
h = 1+3*rp;
f1 = 0.5*(20*cos(20*rp).*h-3*sin(20*rp))./h.^2;
num = -20^2*sin(20*rp).*h.^3 ...
    - 6*h.*(20*cos(20*rp).*h-3*sin(20*rp));
f2 = 0.5*num./h.^4;
z6(idx) = f2+f1./rp;

z = z1+z3+z4+z5+z6;
end
