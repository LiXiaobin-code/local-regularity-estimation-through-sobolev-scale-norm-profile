clc; clear; close all;

mp.Digits(64);

pt_type = 'even';
L = [-0.5, 0.5];
dim = 1;
RBFscale = 1;

m = 0.6:0.1:6;
functype = [0,1,2,3,4];
func_num = numel(functype);
n_list = [5, 7, 9, 11, 15, 20, 25, 30, 35, 40, 45, 50];
n_list = fliplr(n_list);
example01 = struct([]);
for n_idx = 1:numel(n_list)
    n = n_list(n_idx);
    % fprintf('n = %d\n', n);

    dsites = sort(pickpoints(L(1), L(2), n, pt_type));
    dsites_mp = mp(dsites);
    DM = DistanceMatrix(dsites_mp, dsites_mp);
    h = min(pdist(dsites));

    rhs_all = cell(func_num, 1);
    for i = 1:func_num
        rhs = integration2Heaviside(dsites, functype(i));
        rhs = rhs ./ (sqrt(h) * norm(rhs, 2));
        rhs_all{i} = mp(rhs(:));
    end

    RKHSnorms = zeros(numel(m), func_num);
    for j = 1:numel(m)
        nu_j = mp(num2str(m(j), 17)) - mp(num2str(dim, 17))/mp(2);
        IM = Matern_kernel_mp(DM, nu_j, dim, RBFscale);

        for i = 1:func_num
            rhs = rhs_all{i};
            alpha = solve_mp_spd(IM, rhs);
            RKHSnorms(j,i) = double(sqrt(real(rhs' * alpha)));
        end
    end

    example01(n_idx).n = n;
    example01(n_idx).m = m;
    example01(n_idx).RKHSnorms = RKHSnorms;
end

numN = numel(n_list);
numColors = 12;
colors_base = hsv(numColors);
colors_base = circshift(colors_base, -10);
linestyles = {'-','--', '-.', ':'};

for i = 1:func_num
    fig = figure('Position', [1200, 100, 500, 600]);
    hold on; grid on;

    for n_idx = 1:numN
        n = example01(n_idx).n;
        curve = example01(n_idx).RKHSnorms(:, i);
        colorIdx = mod(n_idx-1, numColors) + 1;
        c = colors_base(colorIdx, :);
        ls = linestyles{mod(n_idx-1, numel(linestyles)) + 1};

        semilogy(m, curve, ...
            'Color', c, ...
            'LineStyle', ls, ...
            'LineWidth', 1.6, ...
            'DisplayName', sprintf('$n = %d$', n));
    end

    set(gca, 'YScale', 'log');
    ylim([1e0, 1e8]);
    xlim([0, 6]);
    legend('Location', 'northwest', ...
           'Interpreter', 'latex', ...
           'FontSize', 11, ...
           'Box', 'off');

    % frame_file = fullfile(output_folder, ...
    %     sprintf('Example1_%s_func_%d.png', pt_type, functype(i)));
    % exportgraphics(fig, frame_file, 'Resolution', 400);
    % fprintf('Saved figure: %s\n', frame_file);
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

%%
function y = integration2Heaviside(x,k)
    switch k
        case 0
            f = @(x) x >= 0;
        case 1
            f = @(x) x .* (x >= 0);
        case 2
            f = @(x) 0.5 * x.^2 .* (x >= 0);
        case 3
            f = @(x) (1/6) * x.^3 .* (x >= 0);
        case 4
            f = @(x) (1/24) * x.^4 .* (x >= 0);
        otherwise
            f = @(x) sin(pi*x);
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
