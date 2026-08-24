% Kernel-based interpolation of a step function.
% Frequency-truncated Sobolev kernel with mp arithmetic.
clear; close all; clc;
mp.Digits(34);
%% Settings
N = 41;
xnode = linspace(-2, 2, N).';
fnode = double(xnode > 0);
h = xnode(2) - xnode(1);
xx = linspace(-2, 2, 18000).';
mList = 5:-1:1;
kList = [1, 2];
sigmaList = kList * pi / h;
Nw = 10000;
testBlockSize = 1200;

%% Main loop
Nx = numel(xx);
nM = numel(mList);
nK = numel(kList);

xnode_mp = mp(xnode);
fnode_mp = mp(fnode);
xx_mp = mp(xx);

for jk = 1:nK
    k = kList(jk);
    sigma = sigmaList(jk);
    fprintf('\n=== k = %.1f, sigma = %.6e ===\n', k, sigma);
    omega = linspace(-sigma, sigma, Nw).';
    domega = omega(2) - omega(1);
    omega_mp = mp(omega);
    domega_mp = mp(domega);
    Phi_nodes = exp(1i * (omega_mp * xnode_mp.'));
    Y_all = zeros(Nx, nM + 1);
    for jm = 1:nM
        m = mList(jm);
        fprintf('  m = %.1f (%d/%d)\n', m, jm, nM);
        m_mp = mp(num2str(m, 17));
        weights = (mp(1) / (mp(2) * mp(pi))) .*(mp(1) + omega_mp.^2).^(-m_mp) .* domega_mp;
        weightedPhiNodes = weights .* Phi_nodes;
        K = Phi_nodes' * weightedPhiNodes;
        alpha = solve_mp_spd(K, fnode_mp);
        Y_all(:, jm) = eval_bandlimited_interp_plot(xx, omega, weightedPhiNodes, alpha, testBlockSize);
    end
    Y_all(:, end) = double(xx > 0);
    plot_bandlimited_curves(xx, Y_all, mList);
end



%% Local functions
function fx = eval_bandlimited_interp_plot(xx, omega, weightedPhiNodes, alpha, blockSize)
    Nx = numel(xx);
    fx = zeros(Nx, 1);
    beta = double(weightedPhiNodes * alpha);

    for i1 = 1:blockSize:Nx
        i2 = min(i1 + blockSize - 1, Nx);
        Phi_test_blk = exp(1i * (omega * xx(i1:i2).'));
        fx_blk = real(Phi_test_blk' * beta);
        fx(i1:i2) = fx_blk;
    end
end

function alpha = solve_mp_spd(K, rhs)
    try
        L = chol(K, 'lower');
        alpha = L' \ (L \ rhs);
    catch
        alpha = K \ rhs;
    end
end

function plot_bandlimited_curves(xx, Y_all, mList)
    fig = figure('Color', [1 1 1], 'Position', [200 150 650 500]);
    ax1 = axes('Parent', fig, 'Position', [0.09 0.14 0.80 0.78]);
    hold(ax1, 'on');
    h = plot(ax1, xx, Y_all);
    colors_rainbow = hsv(numel(mList) + 1);
    lineWidths = linspace(3.0, 1.5, numel(mList));
    for jm = 1:numel(mList)
        set(h(jm), ...
            'DisplayName', sprintf('$t = %.1f$', mList(jm)), ...
            'LineWidth', lineWidths(jm), ...
            'Color', colors_rainbow(jm, :));
    end
    set(h(end), ...
        'DisplayName', 'Step function', ...
        'LineWidth', 1.0, ...
        'LineStyle', '--', ...
        'Color', [0 0 0]);
    set(ax1, 'FontName', 'Times New Roman', 'FontSize', 12);
    legend(ax1, 'Location', [0.1 0.651 0.235 0.263], 'FontSize', 13, 'Box', 'off', 'Interpreter', 'latex');
    xlabel(ax1, '$x$', 'Interpreter', 'latex', 'FontName', 'Times New Roman', 'FontSize', 14, 'FontWeight', 'bold');
    ylabel(ax1, '$u_{\sigma,t}(x)$', 'Interpreter', 'latex', 'FontName', 'Times New Roman', 'FontSize', 14, 'FontWeight', 'bold');
    xlim(ax1, [-2 2]);
    ylim(ax1, [-0.2 1.2]);
    box(ax1, 'on');
    x_zoom = [0.08 0.48];
    y_zoom = [0.90 1.15];
    rectangle('Parent', ax1,'Position', [x_zoom(1), y_zoom(1), diff(x_zoom), diff(y_zoom)], 'LineWidth', 1, 'LineStyle', '--', 'EdgeColor', [0.3 0.3 0.3]);
    hold(ax1, 'off');
    ax2 = axes('Parent', fig, 'Position', [0.673 0.413 0.270 0.245]);
    hold(ax2, 'on');
    idxZoom = (xx >= x_zoom(1)) & (xx <= x_zoom(2));
    hz = plot(ax2, xx(idxZoom), Y_all(idxZoom, :), 'LineWidth', 1.3);
    for jm = 1:numel(mList)
        set(hz(jm), 'Color', colors_rainbow(jm, :), 'LineWidth', lineWidths(jm));
    end
    set(hz(end), 'Color', [0 0 0], 'LineWidth', 1, 'LineStyle', '--');
    xlim(ax2, x_zoom);
    ylim(ax2, y_zoom);
    box(ax2, 'on');
    set(ax2, 'FontSize', 9, 'XTick', [], 'YTick', []);
    hold(ax2, 'off');
    annotation(fig, 'textarrow', [0.588 0.817], [0.826 0.658], 'LineWidth', 1);
end
