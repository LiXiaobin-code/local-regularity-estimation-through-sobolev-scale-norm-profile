clc; clear; close all;
%% Basic settings
mp.Digits(64);
point_type = 'even';
dim = 1;
domain = [-1, 1];
nu_values = (0.1:0.1:5.5).';
m_values = nu_values + dim / 2;
num_m = numel(m_values);
func_types = [0, 1, 2, 5];
num_funcs = numel(func_types);
n_list = [11, 21, 41];
num_n = numel(n_list);
rbf_scale = 1;
results(num_n) = struct('n', [], 'eta', [], 'm', m_values, 'point_type', point_type);
inv_eigenvalues_all = cell(num_n, 1);
%% Plot settings
func_labels = { '$f(x) = \chi_{[0,\infty)}(x)$', '$f^{(-1)}(x)$', '$f^{(-2)}(x)$', '$\sin(\pi x)$'};
line_colors = [0.0000 0.4470 0.7410;0.8500 0.3250 0.0980;0.4940 0.1840 0.5560;0.4660 0.6740 0.1880];
line_styles = {'-', '--', '-.', ':'};
%% Compute RKHS norms and inverse eigenvalues
for i_n = 1:num_n
    n = n_list(i_n);
    fprintf('n = %d (%s)\n', n, point_type);
    dsites = sort(pickpoints(domain(1), domain(2), n, point_type));
    dsites_mp = mp(dsites);
    distance_matrix = DistanceMatrix(dsites_mp, dsites_mp);
    q = (domain(2) - domain(1)) * 0.5 / (n - 1);
    rhs_all = cell(num_funcs, 1);
    for i_func = 1:num_funcs
        rhs = integration2Heaviside(dsites, func_types(i_func));
        rhs = rhs ./ (sqrt(2 * q) * norm(rhs, 2));
        rhs_all{i_func} = mp(rhs(:));
    end
    rkhs_norms = zeros(num_m, num_funcs);
    inv_sorted_eigenvalues = zeros(num_m, n);
    for i_m = 1:num_m
        nu = mp(num2str(nu_values(i_m), 17));
        interpolation_matrix = Matern_kernel_mp(distance_matrix, nu, dim, rbf_scale);
        for i_func = 1:num_funcs
            rhs = rhs_all{i_func};
            alpha = solve_mp_spd(interpolation_matrix, rhs);
            rkhs_norms(i_m, i_func) = double(sqrt(real(rhs.' * alpha)));
        end
        eigenvalues = eig(interpolation_matrix);
        sorted_eigenvalues = sort(real(eigenvalues));
        inv_sorted_eigenvalues(i_m, :) = double(1 ./ sorted_eigenvalues(:)).';
    end
    results(i_n).n = n;
    results(i_n).eta = rkhs_norms;
    results(i_n).m = m_values;
    results(i_n).point_type = point_type;
    inv_eigenvalues_all{i_n} = inv_sorted_eigenvalues;
end
%% Plot eta growth curves
for i_n = 1:num_n
    inv_sorted_eigenvalues = inv_eigenvalues_all{i_n};
    q = (domain(2) - domain(1)) * 0.5 / (n_list(i_n) - 1);
    kappa = pi / 2;
    sigma_1 = q / kappa;
    figure('Position', [1100, 10, 500, 600]);
    hold on;
    grid on;
    curve_handles = gobjects(num_funcs, 1);
    for i_func = 1:num_funcs
        eta_values = results(i_n).eta(:, i_func);
        curve_handles(i_func) = semilogy(m_values, eta_values, ...
            'Color', line_colors(i_func, :), ...
            'LineStyle', line_styles{i_func}, ...
            'LineWidth', 1.8, ...
            'DisplayName', func_labels{i_func});
    end
    h = plot(dim / 2 * ones(80, 1), 10.^linspace(-2, 5, 80), 'o');
    set(h, 'Color', [0 0 0], 'Marker', 'o', 'MarkerFaceColor', [0 0 0], 'MarkerEdgeColor', [0 0 0], 'MarkerSize', 1.5, 'HandleVisibility', 'off');
    start_idx = 15;
    end_idx = 30;
    y_lambda = sqrt(inv_sorted_eigenvalues(start_idx:end_idx, 1));
    y_sigma = (sqrt(1 / (rbf_scale^2 * sigma_1^2))).^nu_values(start_idx:end_idx);
    semilogy(nu_values(start_idx:end_idx) + dim / 2, y_lambda, '-', 'Color', [0 0 0], 'LineWidth', 1, 'HandleVisibility', 'off');
    semilogy(nu_values(start_idx:end_idx) + dim / 2, y_sigma, '--', 'Color', [0 0 0], 'LineWidth', 1, 'HandleVisibility', 'off');
    k1 = log10(1 / sigma_1);
    p = polyfit(nu_values(15:35) + dim / 2, ...
        log10(sqrt(inv_sorted_eigenvalues(15:35, 1))), 1);
    k2 = p(1);
    rotation_angles = [0, rad2deg(atan(k1)), rad2deg(atan(k2)), 0];
    text_positions = [dim / 2 - 0.1, 5e-1 * 0.5;
                      3.4, 1.5 * 1.05 * (1 / sigma_1)^nu_values(end_idx);
                      3.6, 0.9 * 0.95 * sqrt(inv_sorted_eigenvalues(end_idx, 1))];
    text_labels = { '$\frac{d}{2}$', '$(\pi/(2q_{X,\Omega}))^{m-d/2}$', '$\lambda^{-1/2}_{min}(\Phi_m(X,X))$', '$q_{X,\Omega}^{d/2-m}\lambda^{1/2}_{min}$'};
    for i_text = 1:3
        text(text_positions(i_text, 1), text_positions(i_text, 2), text_labels{i_text}, 'Interpreter', 'latex', 'FontSize', 12, 'Color', 'k', 'Rotation', rotation_angles(i_text), 'HorizontalAlignment', 'left', 'FontName', 'Times New Roman');
    end
    set(gca, 'YScale', 'log');
    xlabel('$m$', 'Interpreter', 'latex', 'FontName', 'Times New Roman', 'FontSize', 14, 'FontWeight', 'bold');
    ylabel('$\eta(m)$', 'Interpreter', 'latex', 'FontName', 'Times New Roman', 'FontSize', 14, 'FontWeight', 'bold');
    ylim([5e-1, 1e8]);
    legend(curve_handles, 'Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 13, 'Box', 'off');
end
%%
function DM = DistanceMatrix(dsites, ctrs)
    [M, ~] = size(dsites);
    [N, s] = size(ctrs);
    DM = zeros(M, N);
    for d = 1:s
        [dr, cc] = ndgrid(dsites(:, d), ctrs(:, d));
        DM = DM + (dr - cc).^2;
    end
    DM = sqrt(DM);
end

%%
function y = integration2Heaviside(x, k)
    switch k
        case 0, f = @(x) x >= 0;
        case 1, f = @(x) x .* (x >= 0);
        case 2, f = @(x) 0.5  * x.^2 .* (x >= 0);
        case 3, f = @(x) (1/6)  * x.^3 .* (x >= 0);
        case 4, f = @(x) (1/24) * x.^4 .* (x >= 0);
        otherwise, f = @(x) sin(pi * x);
    end
    y = double(f(x));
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
function [x, spacestr] = pickpoints(a, b, N, spaceopt, ep, alpha) 
    if nargin < 6 || isempty(alpha)
        alpha = 1; %#ok<NASGU>
    end
    if nargin < 5 || isempty(ep)
        ep = 0;
    end
    if nargin < 4 || isempty(spaceopt)
        spaceopt = 'even';
    end
    validate_inputs(a, b, N);
    spaceopt = lower(char(spaceopt));
    if N == 1
        x = (a + b) / 2;
        spacestr = ' single point';
        return;
    end
    switch spaceopt
        case {'even', 'unif'}
            x = linspace(a, b, N).';
            spacestr = ' evenly spaced';
        case 'inner'
            sigma = 1 / (2 * sqrt(ep^2 + 0.5 * sqrt(4 * ep^4 + 1)));
            p = linspace(1 / (2 * N - 1), (2 * N - 1) / (2 * N), N);
            z = sqrt(2) * sigma * erfinv(2 * p - 1);
            xmin = min(z);
            xmax = max(z);
            x = a + (b - a) * (z - xmin) / (xmax - xmin);
            x = x(:);
            spacestr = ' central cluster';
        case 'cheb'
            theta = pi * (0:N-1).' / (N-1);
            x = -0.5 * (b - a) * cos(theta) + 0.5 * (b + a);
            spacestr = ' Chebyshev points';
        case {'halton', 'halt'}
            xh = halton_base2(N);
            x = a + (b - a) * xh;
            spacestr = ' halton points';
        case 'rand'
            x = a + (b - a) * rand(N, 1);
            spacestr = ' random points';
        otherwise
            error('pickpoints:badOption', ...
                'Unrecognized spaceopt = %s.', spaceopt);
    end
end
function validate_inputs(a, b, N)
%VALIDATE_INPUTS Check input arguments.
    if ~isscalar(a) || ~isscalar(b) || ~isnumeric(a) || ~isnumeric(b)
        error('pickpoints:badDomain', ...
            'The interval endpoints a and b must be numeric scalars.');
    end
    if ~isscalar(N) || N <= 0 || N ~= round(N)
        error('pickpoints:badPointNumber', ...
            'N must be a positive integer.');
    end
end
function xh = halton_base2(N)
%HALTON_BASE2 Generate the first N points of the base-2 Halton sequence.
    xh = zeros(N, 1);
    for i = 1:N
        index = i;
        factor = 1 / 2;
        value = 0;
        while index > 0
            value = value + factor * mod(index, 2);
            index = floor(index / 2);
            factor = factor / 2;
        end
        xh(i) = value;
    end
end