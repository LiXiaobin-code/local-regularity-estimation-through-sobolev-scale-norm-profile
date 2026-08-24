clc; clear; close all;

mp.Digits(64);
pt_type = 'even';
dim = 1;
style_mode = 'li';
m_values = 0.6:0.05:6;
epsilon_modes = {'inv_m', 'eps_0p6', 'eps_0p8', 'eps_1', 'm'};
epsilon_labels = {'$\epsilon = 1/m$', '$\epsilon = 0.6$', '$\epsilon = 0.8$', '$\epsilon = 1$', '$\epsilon = m$'};

A = [
    -0.6098  1.2000  -0.2096  4.2401;
    -0.6088  1.2000  -0.2086  4.2151;
    -0.6078  1.2000  -0.2076  4.1901;
    -0.6068  1.2000  -0.2066  4.1651;
    -0.6058  1.2000  -0.2056  4.1401;
    -0.6048  1.2000  -0.2046  4.1151;
    -0.6038  1.2000  -0.2036  4.0900;
    -0.6028  1.2000  -0.2026  4.0650;
    -0.6018  1.2000  -0.2016  4.0400;
    -0.6008  1.2000  -0.2006  4.0150;
    -0.5998  1.2000  -0.1996  4.0100;
    -0.5988  1.2001  -0.1986  4.0350;
    -0.5978  1.2005  -0.1976  4.0600;
    -0.5968  1.2010  -0.1966  4.0850;
    -0.5958  1.2018  -0.1956  4.1101;
    -0.5948  1.2027  -0.1946  4.1351;
    -0.5938  1.2038  -0.1936  4.1601;
    -0.5928  1.2052  -0.1926  4.1851;
    -0.5918  1.2067  -0.1916  4.2101;
    -0.5908  1.2085  -0.1906  4.2351
];
plot_min_eigenvalue_curves(A, m_values, epsilon_modes, epsilon_labels, dim, pt_type, style_mode, pwd);
plot_rkhs_norm_curves(A, m_values, epsilon_modes, epsilon_labels, dim, pt_type, style_mode, pwd);

function plot_min_eigenvalue_curves(A, m_values, epsilon_modes, epsilon_labels, dim, pt_type, style_mode, output_folder)
dsites = 0.5 * shift01_local(A(:,1));
DM = DistanceMatrix(mp(dsites), mp(dsites));
numM = numel(m_values);
numShapes = numel(epsilon_modes);
min_eig_all = zeros(numM, numShapes);

for s = 1:numShapes
    fprintf('Shape type: %s (%s points)\n', epsilon_modes{s}, pt_type);
    for j = 1:numM
        m_j = m_values(j);
        epsilon_j = get_epsilon(epsilon_modes{s}, m_j);
        nu_j = mp(num2str(m_j, 17)) - mp(num2str(dim, 17)) / mp(2);
        IM = Matern_kernel_mp(DM, nu_j, dim, epsilon_j);
        eigvals = eig(IM);
        min_eig_all(j, s) = double(min(real(eigvals)));
        % fprintf('  m = %.2f, epsilon = %.4f, min_eig = %.6e\n', m_j, epsilon_j, min_eig_all(j, s));
    end
end

[colors, linestyles, markers, marker_sizes] = line_style_config(style_mode);
marker_indices = round(linspace(1, numM, min(12, numM)));

fig = figure('Position', [1100, 10, 500, 600]); hold on; grid on;
hPlots = gobjects(numShapes, 1);

for s = 1:numShapes
    hPlots(s) = semilogy(m_values, 1 ./ sqrt(abs(min_eig_all(:, s))), ...
        'Color', colors(s,:), ...
        'LineStyle', linestyles{s}, ...
        'Marker', markers{s}, ...
        'MarkerIndices', marker_indices, ...
        'MarkerSize', marker_sizes(s), ...
        'LineWidth', 1.8, ...
        'DisplayName', epsilon_labels{s});
end

set(gca, 'YScale', 'log');
xlim([0, 6]); xticks(0:6); xticklabels({'0', '1', '2', '3', '4', '5', '6'});
ylim([1e-2, 1e16]);
legend(hPlots, 'Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 14, 'Box', 'off');

% n = numel(dsites);
% file1 = sprintf('%s/%s_min_eigenvalue_n%d_eig.png', output_folder, pt_type, n);
% file2 = sprintf('%s/Example1_%s_min_eigenvalue_epsilon.png', output_folder, pt_type);
% exportgraphics(fig, file1, 'Resolution', 400);
% exportgraphics(fig, file2, 'Resolution', 400);
% fprintf('Saved figure: %s\n', file1);
% fprintf('Saved figure: %s\n', file2);
end

function plot_rkhs_norm_curves(A, m_values, epsilon_modes, epsilon_labels, dim, pt_type, style_mode, output_folder)
functype = [1, 2];
numFunc = numel(functype);
numM = numel(m_values);
numShapes = numel(epsilon_modes);

dsites_all = {0.5 * shift01_local(A(:,1)), 0.5 * shift01_local(A(:,3))};
rhs_all = {shift01_local(A(:,2) - 1.2), shift01_local(A(:,4) - 4)};
DM_all = cell(1, numFunc);

for i = 1:numFunc
    h_i = min(pdist(dsites_all{i}));
    rhs_all{i} = rhs_all{i} ./ (sqrt(h_i) * norm(rhs_all{i}, 2));
    DM_all{i} = DistanceMatrix(mp(dsites_all{i}), mp(dsites_all{i}));
    rhs_all{i} = mp(rhs_all{i}(:));
end

eta_all = zeros(numM, numFunc, numShapes);

for s = 1:numShapes
    fprintf('Shape type: %s (%s points)\n', epsilon_modes{s}, pt_type);
    for j = 1:numM
        m_j = m_values(j);
        epsilon_j = get_epsilon(epsilon_modes{s}, m_j);
        nu_j = mp(num2str(m_j, 17)) - mp(num2str(dim, 17)) / mp(2);
        for i = 1:numFunc
            IM = Matern_kernel_mp(DM_all{i}, nu_j, dim, epsilon_j);
            alpha = solve_mp_spd(IM, rhs_all{i});
            eta_all(j, i, s) = double(sqrt(real(rhs_all{i}.' * alpha)));
        end
    end
end

[colors, linestyles, markers, marker_sizes] = line_style_config(style_mode);
marker_indices = round(linspace(1, numM, min(12, numM)));

for i = 1:numFunc
    fig = figure('Position', [1200, 100, 500, 600]); hold on; grid on;
    hPlots = gobjects(numShapes, 1);

    for s = 1:numShapes
        hPlots(s) = semilogy(m_values, eta_all(:, i, s), ...
            'Color', colors(s,:), ...
            'LineStyle', linestyles{s}, ...
            'Marker', markers{s}, ...
            'MarkerIndices', marker_indices, ...
            'MarkerSize', marker_sizes(s), ...
            'LineWidth', 2, ...
            'DisplayName', epsilon_labels{s});
    end

    set(gca, 'YScale', 'log');
    ylim([1e-2, 1e16]);
    xlim([0, 6]);
    xticks(0:6);
    xticklabels({'0', '1', '2', '3', '4', '5', '6'});
    legend(hPlots, 'Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 14, 'Box', 'off');

    % frame_file = sprintf('%s/Example1_%s_func_%d_epsilon.png', output_folder, pt_type, functype(i));
    % exportgraphics(fig, frame_file, 'Resolution', 400);
    % fprintf('Saved figure: %s\n', frame_file);
end
end

function epsilon = get_epsilon(mode, m)
switch mode
    case 'inv_m', epsilon = 1 / m;
    case 'eps_0p6', epsilon = 0.6;
    case 'eps_0p8', epsilon = 0.8;
    case 'eps_1', epsilon = 1;
    case 'm', epsilon = m;
    otherwise, error('Unknown epsilon mode: %s', mode);
end
end

function DM = DistanceMatrix(dsites, ctrs)
[M, s1] = size(dsites); [N, s2] = size(ctrs);
if s1 ~= s2, error('Point dimensions do not match.'); end
if isa(dsites, 'mp') || isa(ctrs, 'mp'), DM = mp(zeros(M, N)); else, DM = zeros(M, N); end
for d = 1:s1
    [dr, cc] = ndgrid(dsites(:, d), ctrs(:, d));
    DM = DM + (dr - cc).^2;
end
DM = sqrt(DM);
end

function K = Matern_kernel_mp(DM, nu, dim, RBFscale)
if ~isa(DM, 'mp'), DM = mp(DM); end
if ~isa(nu, 'mp'), nu = mp(num2str(nu, 17)); end
dim_mp = mp(num2str(dim, 17));
if isa(RBFscale, 'mp'), scale_mp = RBFscale; else, scale_mp = mp(num2str(RBFscale, 17)); end
z = scale_mp .* DM;
is_zero = double(DM) == 0;
z_safe = z;
z_safe(is_zero) = mp(1);
coeff = mp(2)^(mp(1) - nu - dim_mp/mp(2)) / gamma(nu + dim_mp/mp(2));
K = coeff .* besselk(nu, z_safe) .* z_safe.^nu;
K0 = mp(2)^(-dim_mp/mp(2)) * gamma(nu) / gamma(nu + dim_mp/mp(2));
K(is_zero) = K0;
end

function alpha = solve_mp_spd(K, rhs)
try
    L = chol(K, 'lower');
    alpha = L' \ (L \ rhs);
catch
    alpha = K \ rhs;
end
end

function x = shift01_local(x)
x = x(:);
xmin = min(x);
xmax = max(x);
if xmax == xmin
    x = zeros(size(x));
else
    x = (x - xmin) / (xmax - xmin);
end
end

function [plot_colors, line_styles, markers, marker_sizes] = line_style_config(style_mode)
switch lower(style_mode)
    case 'original'
        plot_colors = [1 0.5 0; 0 1 0; 0 1 1; 0 0 1; 1 0 0];
        line_styles = {'-', '-', '-', '--', '--'};
        markers = {'none', 'none', 'none', 'none', 'none'};
        marker_sizes = [5, 5, 5, 5, 5];
    case 'contrast'
        plot_colors = [0.000 0.447 0.741; 0.850 0.325 0.098; 0.929 0.694 0.125; 0.494 0.184 0.556; 0.466 0.674 0.188];
        line_styles = {'-', '--', '-.', ':', '-'};
        markers = {'none', 'none', 'none', 'none', 'none'};
        marker_sizes = [5, 5, 5, 5, 5];
    case 'colorblind'
        plot_colors = [0.000 0.447 0.698; 0.902 0.624 0.000; 0.000 0.620 0.451; 0.800 0.475 0.655; 0.835 0.369 0.000];
        line_styles = {'-', '--', '-.', ':', '-'};
        markers = {'none', 'none', 'none', 'none', 'none'};
        marker_sizes = [5, 5, 5, 5, 5];
    case 'mono'
        plot_colors = [0.00 0.00 0.00; 0.20 0.20 0.20; 0.40 0.40 0.40; 0.60 0.60 0.60; 0.80 0.80 0.80];
        line_styles = {'-', '--', '-.', ':', '-'};
        markers = {'o', 's', '^', 'd', '*'};
        marker_sizes = [5, 5, 5, 5, 5];
    case 'li'
        plot_colors = [0.000 0.447 0.741; 0.850 0.325 0.098; 0.929 0.694 0.125; 0.494 0.184 0.556; 0.466 0.674 0.188];
        line_styles = {'-', '-.', '--', ':', '-'};
        markers = {'o', 'none', 'none', 'none', '+'};
        marker_sizes = [5, 5, 5, 5, 10];
    otherwise
        error('Unknown style_mode: %s', style_mode);
end
end