clc; clear; close all;

mp.Digits(34);


n = 41; dim = 1; L = [-1, 1]; RBFscale = 1;
dsites = sort(pickpoints(L(1), L(2), n, 'even'));
dsites_mp = mp(dsites);
DM = DistanceMatrix(dsites_mp, dsites_mp);
q = 0.5 * min(pdist(dsites));

nuset = (0.1:0.01:5).';
m = nuset + dim/2;
functype = [0, 1, 2, 5];
funcNum = numel(functype);

rhs_all = cell(funcNum, 1);
for i = 1:funcNum
    rhs = integration2Heaviside(dsites, functype(i));
    rhs = rhs ./ (sqrt(2*q) * norm(rhs, 2));
    rhs_all{i} = mp(rhs(:));
end

RKHSnorms = zeros(numel(nuset), funcNum);
for j = 1:numel(nuset)
    % fprintf('nu index %d/%d\n', j, numel(nuset));
    nu = mp(num2str(nuset(j), 17));
    IM = Matern_kernel_mp(DM, nu, dim, RBFscale);
    for i = 1:funcNum
        rhs = rhs_all{i};
        alpha = solve_mp_spd(IM, rhs);
        RKHSnorms(j, i) = double(sqrt(real(rhs' * alpha)));
    end
end

colors = [0.0000 0.4470 0.7410; 0.8500 0.3250 0.0980; 0.4940 0.1840 0.5560; 0.4660 0.6740 0.1880];
linestyles = {'-', '--', '-.', ':'};
functypes_name = {'$f(x) = \chi_{[0,\infty)}(x)$', '$f^{(-1)}(x)$', '$f^{(-2)}(x)$', '$\sin(\pi x)$'};

fig = figure('Position', [1100, 10, 600, 600]); hold on;
for i = 1:funcNum
    semilogy(m, RKHSnorms(:, i), 'Color', colors(i,:), 'LineStyle', linestyles{i}, 'LineWidth', 1.8);
end
grid on; set(gca, 'YScale', 'log');
xlabel('$m$', 'Interpreter', 'latex', 'FontName', 'Times New Roman', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('$\eta(m)$', 'Interpreter', 'latex', 'FontName', 'Times New Roman', 'FontSize', 15, 'FontWeight', 'bold');
xlim([0, 5]); xticks(0:1:5); xticklabels({'0', '1', '2', '3', '4', '5'}); ylim([1e-1, 1e8]);

h_legend = legend(functypes_name, 'Location', 'northwest', 'Box', 'off', 'Interpreter', 'latex');
set(h_legend, 'FontName', 'Times New Roman', 'FontSize', 15);

nx = 100;
plot((dim/2) * ones(nx, 1), 10.^linspace(0, 5, nx), '--', 'Color', [0 0 0], ...
    'MarkerFaceColor', [0 0 0], 'MarkerEdgeColor', [0 0 0], 'MarkerSize', 2.5, 'HandleVisibility', 'off');

text(dim/2 - 0.1, 0.5, '$\frac{d}{2}$', 'Interpreter', 'latex', 'FontSize', 15, ...
    'Color', 'k', 'HorizontalAlignment', 'left', 'FontName', 'Times New Roman');

target_curve = 3;
idx_fit = [find(abs(m - 4.5) < 1e-12, 1), ...
           find(abs(m - 5.0) < 1e-12, 1)];
x_fit = m(idx_fit);
y_fit = log10(RKHSnorms(idx_fit, target_curve));
p = polyfit(x_fit, y_fit, 1);
k1 = p(1); b1 = p(2); m_star = -b1 / k1;

m_fit_line = (2.5:0.01:5.5).';
y_fit_line = 10.^(k1 * m_fit_line + b1);
semilogy(m_fit_line, y_fit_line, '--', 'Color', colors(target_curve,:), 'LineWidth', 1, 'HandleVisibility', 'off');
semilogy(x_fit, 10.^y_fit, 'x', 'Color', colors(target_curve,:), 'MarkerSize', 10, ...
    'LineWidth', 2.5, 'MarkerEdgeColor', colors(target_curve,:), 'HandleVisibility', 'off');
semilogy(m_star, 1, 'o', 'Color', colors(target_curve,:), 'MarkerFaceColor', colors(target_curve,:), ...
    'MarkerEdgeColor', colors(target_curve,:), 'HandleVisibility', 'off');

text(2.35, 1.2e2, '$m_{\eta}^*$', 'Interpreter', 'latex', 'FontSize', 12, 'Color', 'k', 'FontName', 'Times New Roman');
text(2.4, 0.5, '$\widehat{m}_{\eta}^*$', 'Interpreter', 'latex', 'FontSize', 12, 'Color', 'k', 'FontName', 'Times New Roman');

eta = RKHSnorms(:, 3);
dx = gradient(eta);
dxx = gradient(dx);
kappa = dxx ./ (1 + dx.^2).^(3/2);

[~, kmax_IDX] = max(kappa, [], 1);
fprintf('Curvature max m = %.6f\n', m(kmax_IDX));

annotation('arrow', [0.536 0.6317], [0.385 0.323]);
annotation('arrow', [0.13 0.90], [0.20 0.20]);

% figure;
% plot(m,kappa);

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

function y = integration2Heaviside(x, k)
    switch k
        case 0, f = @(x) x >= 0;
        case 1, f = @(x) x .* (x >= 0);
        case 2, f = @(x) 0.5 * x.^2 .* (x >= 0);
        case 3, f = @(x) (1/6) * x.^3 .* (x >= 0);
        case 4, f = @(x) (1/24) * x.^4 .* (x >= 0);
        otherwise, f = @(x) sin(pi*x);
    end
    y = double(f(x));
end

function K = Matern_kernel_mp(DM, nu, dim, RBFscale)
    if ~isa(DM, 'mp'), DM = mp(DM); end
    if ~isa(nu, 'mp'), nu = mp(num2str(nu, 17)); end
    dim_mp = mp(num2str(dim, 17));
    if isa(RBFscale, 'mp'), scale_mp = RBFscale; else, scale_mp = mp(num2str(RBFscale, 17)); end
    z = scale_mp .* DM;
    is_zero = double(DM) == 0;
    z_safe = z; z_safe(is_zero) = mp(1);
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

function [x, spacestr] = pickpoints(a, b, N, spaceopt)
    if nargin < 4, spaceopt = 'even'; end
    switch lower(spaceopt)
        case {'even', 'unif'}
            x = linspace(a, b, N).'; spacestr = ' evenly spaced';
        case 'cheb'
            x = -0.5*(b-a)*cos(pi*(0:N-1)/(N-1)).' + 0.5*(b+a); spacestr = ' Chebyshev points';
        case {'halton', 'halt'}
            h = haltonset(1); xh = net(h, N); x = (b-a)*xh + a; spacestr = ' halton points';
        case 'rand'
            x = (b-a)*rand(N, 1) + a; spacestr = ' random points';
        otherwise
            error('Unrecognized spaceopt=%s', spaceopt);
    end
end