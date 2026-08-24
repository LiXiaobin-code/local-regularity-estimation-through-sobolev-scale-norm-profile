%% Solving reduced shallow-water equations on manifold with AP-cp-WENO using TVD-RK3 [3D]
function APcpWENO_3D_fast_SWE()
%% Path setup
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
addpath(fullfile(projectRoot, 'cp_matrices'));
addpath(fullfile(projectRoot, 'surfaces'));

%% Parameters
dx = 0.025;                 % grid size
r = 1;                      % radius parameter

surface = 'Torus';          % Torus need dx <= 0.05
fluxcase = 'reduced_swe_break';
caseC = '1n10';             % Directional vector V
T = r;                      % speed factor in the flux
c = 1;                      % LF diffusion parameter
Tf = 4;                     % final time requested as T = 4
CFL = 0.45;                 % CFL condition
g = 9.812;                  % gravity for SWE
plotstep = 10; stopinit = 0; plotN = 300;

penalty_fun = 'exp';
pp = 7; aa = 32;

opt = [];
opt.wenoeps = 1e-12;
%% Flux reconstruction scheme
WENO = 'WENO5';             % WENO5, WENO3, upwind1
wenoweight = -10;           % 10: ideal weight, -10: WENO-JS, -20: WENO-Z
%% cp extension scheme
interp = 'ENO';             % WENO, ENO, Lagrange
opt.forceWeights = -10;     % 10: ideal weight, -10: smoothness indicator, -11: ENO3

%% Shock detection
shockdetect = "m_sweep";
knnNumber = 50;
RBFscale = 3.0;
nativeNormNu = [0.1, 3.0, 4.0];

%% Fast options
fast = struct();
fast.useFastShockDetector = true;
fast.detectorBatchColumns = 4096;
fast.useFastENO = true;
fast.useFastENOIndex = true;
fast.useCacheFile = true;
fast.cacheRoot = fullfile(projectRoot, 'Output', 'cache');
fast.useDistanceMatrixGrouping = true;
fast.distanceTolerance = 1e-12;

%% Find closest points on the surface
switch surface
    case 'Sphere'
        %% Grid in embedding space
        x1d = (-r-1:dx:r+1)'; y1d = x1d; z1d = x1d;
        [xx, yy, zz] = meshgrid(x1d, y1d, z1d);
        %% Plotting grid of Sphere
        [xp,yp,zp] = paramSphere(plotN-1);
        xp1 = xp(:); yp1 = yp(:); zp1 = zp(:);
        %% Closest points to Sphere
        [cpx, cpy, cpz, dist] = cpSphere(xx,yy,zz);
        cpxg = cpx(:); cpyg = cpy(:); cpzg = cpz(:);
    case 'Torus'
        R = 1; r = 0.5;
        %% Grid in embedding space
        x1d = (-3:dx:3)'; y1d = x1d; z1d = x1d;
        [xx, yy, zz] = meshgrid(x1d, y1d, z1d);
        %% Plotting grid of Torus
        [xp,yp,zp] = paramTorus(plotN-1,R,r);
        xp1 = xp(:); yp1 = yp(:); zp1 = zp(:);
        %% Closest points to Torus
        [cpx, cpy, cpz, dist] = cpTorus(xx,yy,zz,R,r);
        cpxg = cpx(:); cpyg = cpy(:); cpzg = cpz(:);
end

%% Banding: do calculation in a narrow band around the surface
dim = 3;
p = 5;           % interp degree
opStenRad = 3;   % stencil radius of the spatial discretization

bw = 1.0001*sqrt((dim-1)*((p+1)/2)^2 + ((opStenRad+(p+1)/2)^2));
band = find(abs(dist) <= bw*dx); band = unique(band);

% store closest points in the band
cpxg = cpxg(band); cpyg = cpyg(band); cpzg = cpzg(band);
xg = xx(band); yg = yy(band); zg = zz(band);
dist = dist(band); dist = abs(dist);
switch penalty_fun
    case 'power'
        penalty_parameter = (dist./max(dist)).^pp;
    case 'exp'
        penalty_parameter = 1 - exp(-aa*(dist./max(dist)).^pp);
    case 'step'
        penalty_parameter = ( dist <= 4*dx ).*0 + ( dist > 4*dx ).*1;
    case 'one'
        penalty_parameter = ones(size(xg));
    case 'zero'
        penalty_parameter = zeros(size(xg));
end

%% Parameterize by angle and sort
[th, phi, ~] = cart2sph(xg,yg,zg);
[th,sortidx] = sort(th); phi = phi(sortidx);
cpxg = cpxg(sortidx); cpyg = cpyg(sortidx); cpzg = cpzg(sortidx);
xg = xg(sortidx); yg = yg(sortidx); zg = zg(sortidx);
band = band(sortidx); dist = dist(sortidx);
penalty_parameter = penalty_parameter(sortidx);

%% Build native norm cache for m_sweep shock detection
if shockdetect == "m_sweep"
    disp('Constructing native norm cache for m_sweep shock detection...');
    nativeNormCacheFile = '';
    if fast.useCacheFile
        nativeNormCacheFile = fullfile(fast.cacheRoot, ...
            sprintf('native_norm_dx%.6g_knn%d_rbf%.6g_n%d_group%d_tol%.0e.mat', ...
            dx, knnNumber, RBFscale, numel(xg), ...
            fast.useDistanceMatrixGrouping, fast.distanceTolerance));
    end
    nativeNormCache = buildNativeNormCache_fast( ...
        [xg, yg, zg], knnNumber, RBFscale, nativeNormNu, ...
        fast.useDistanceMatrixGrouping, fast.distanceTolerance, nativeNormCacheFile);
    fprintf('m_sweep cache done: %d points, %d local patterns\n', ...
        nativeNormCache.numPoints, nativeNormCache.numPatterns);
else
    nativeNormCache = [];
end

%% Define F for G.C. condition
switch surface
    case 'Sphere'
        n = [xg,yg,zg]./vecnorm([xg,yg,zg],2,2);
    case 'Torus'
        tmp = (sqrt(xg.^2 + yg.^2) - R)./sqrt(xg.^2 + yg.^2);
        Fx = 2*xg.*tmp; Fy = 2*yg.*tmp; Fz = 2*zg;
        normal = [Fx,Fy,Fz];
        n = normal./vecnorm(normal,2,2);
end
ONE = ones(size(xg)); ZERO = zeros(size(xg));
switch caseC
    case '001'
        C = [ZERO ZERO ONE]; nameC = '[0 0 1]';
    case '002'
        C = [ZERO ZERO 2*ONE]; nameC = '[0 0 2]';
    case '005'
        C = [ZERO ZERO 5*ONE]; nameC = '[0 0 5]';
    case '0s1'
        C = [ZERO 0.4*ONE ONE]; nameC = '[0 0.4 1]';
    case '011'
        C = [ZERO ONE ONE]; nameC = '[0 1 1]';
    case '012'
        C = [ZERO ONE 2*ONE]; nameC = '[0 1 2]';
    case '015'
        C = [ZERO ONE 5*ONE]; nameC = '[0 1 5]';
    case '100'
        C = [ONE ZERO ZERO]; nameC = '[1 0 0]';
    case '111'
        C = [ONE ONE ONE]; nameC = '[1 1 1]';
    case '115'
        C = [ONE ONE 5*ONE]; nameC = '[1 1 5]';
    case '1n10'
        C = [ONE -ONE ZERO]; nameC = '[1 -1 0]';
    case '110'
        C = [ONE ONE ZERO]; nameC = '[1 1 0]';
    case '1pi0'
        C = [ONE pi*ONE ZERO]; nameC = '[1 pi 0]';
    case 'dual'
        C = [ONE -ONE ZERO]; C2 = 5*C; nameC = 'dual';
    otherwise
        error('no such C')
end
TVF = cross(n,C,2);
w1 = TVF(:,1); w2 = TVF(:,2); w3 = TVF(:,3);
if strcmp(caseC,'dual')
    TVF2 = cross(n,C2,2);
    w4 = TVF2(:,1); w5 = TVF2(:,2); w6 = TVF2(:,3);
else
    w4 = w1; w5 = w2; w6 = w3;
end

%% Initial data
switch fluxcase
    case 'reduced_swe'
        h0 = 1; amp = 2;
        theta0 = 5*pi/4; beta = 20;
        q1 = h0 + amp*exp(-beta*(th-theta0).^2);
        q2 = zeros(size(th));
    case 'reduced_swe_patch'
        h0 = 1; amp = 2;
        qfun = @(th, phi) ( (th >= 1.1*pi) & (th <= 1.4*pi) & ...
            (phi >= 0.0667*pi) & (phi <= 0.2667*pi)).*amp;
        q1 = qfun(th,phi) + h0;
        q2 = zeros(size(th));
        if strcmp(surface,'Torus')
            a = 3*pi/4; b = -pi/2; cc = pi/4;
            qfun = @(th) 1 + exp(-(5*(th-a)).^2) + ...
                exp(-(5*(th-b)).^2) + exp(-(5*(th-cc)).^2);
            q1 = qfun(th); q2 = zeros(size(th));
        end
    case 'reduced_swe_break'
        hL = 2; hR = 1;
        q1 = hR*ones(size(th));
        q1(th < -pi/4) = hL;
        q1(th > pi - pi/4) = hL;
        q2 = zeros(size(th));
        if strcmp(surface,'Sphere')
            warning('check init before proceed, this is originally designed for torus')
        end
    otherwise
        error('No implementation for this flux')
end

maxspeed = @(q1_in,q2_in) max(abs(q2_in) + sqrt(g*q1_in));
wpfun = @(q1_in,q2_in) q2_in + 2*sqrt(g*q1_in);
wmfun = @(q1_in,q2_in) q2_in - 2*sqrt(g*q1_in);
wp = wpfun(q1,q2); wm = wmfun(q1,q2);

%% Construct interpolation and derivative matrices
disp('Constructing interpolation and derivative matrices');

%% Create differentiation matrices
[Dxb,~, Dyb,~, Dzb,~] = firstderiv_upw1_3d_matrices(x1d,y1d,z1d, band);

cp.dim = 3; cp.x1d = x1d; cp.y1d = y1d; cp.z1d = z1d;
cp.band = band; cp.cpx = cpxg; cp.cpy = cpyg; cp.cpz = cpzg;
% notation: Neighbour East = "NE", etc
[NE, NW, NN, NS, NU, ND] = neighbourMatrices(cp, cp.band, cp.band);
switch interp
    case 'Lagrange'
        Cache1 = interp3_matrix(x1d, y1d, z1d, cpxg, cpyg, cpzg, p, band);
        Cache2 = Cache1;
        PlotCache1 = interp3_matrix(x1d, y1d, z1d, xp1, yp1, zp1, p, band);
        PlotCache2 = PlotCache1;
    case 'WENO'
        Cache1 = weno6_interp(cp, q1, [cp.cpx cp.cpy cp.cpz], true, opt);
        Cache2 = weno6_interp(cp, q2, [cp.cpx cp.cpy cp.cpz], true, opt);
        PlotCache1 = weno6_interp(cp, q1, [xp1 yp1 zp1], true, opt);
        PlotCache2 = weno6_interp(cp, q2, [xp1 yp1 zp1], true, opt);
    case 'ENO'
        if fast.useFastENO && isfield(fast, 'useFastENOIndex') && fast.useFastENOIndex
            Cache1 = eno5_interp_fast_index(cp, q1, [cp.cpx cp.cpy cp.cpz], true);
            Cache2 = eno5_interp_fast_index(cp, q2, [cp.cpx cp.cpy cp.cpz], true);
            PlotCache1 = eno5_interp_fast_index(cp, q1, [xp1 yp1 zp1], true);
            PlotCache2 = eno5_interp_fast_index(cp, q2, [xp1 yp1 zp1], true);
        elseif fast.useFastENO
            Cache1 = eno5_interp_fast(cp, q1, [cp.cpx cp.cpy cp.cpz], true);
            Cache2 = eno5_interp_fast(cp, q2, [cp.cpx cp.cpy cp.cpz], true);
            PlotCache1 = eno5_interp_fast(cp, q1, [xp1 yp1 zp1], true);
            PlotCache2 = eno5_interp_fast(cp, q2, [xp1 yp1 zp1], true);
        else
            Cache1 = eno5_interp(cp, q1, [cp.cpx cp.cpy cp.cpz], true);
            Cache2 = eno5_interp(cp, q2, [cp.cpx cp.cpy cp.cpz], true);
            PlotCache1 = eno5_interp(cp, q1, [xp1 yp1 zp1], true);
            PlotCache2 = eno5_interp(cp, q2, [xp1 yp1 zp1], true);
        end
end
q1Output = interp_helper_fast(q1,interp,Cache1,fast);
q2Output = interp_helper_fast(q2,interp,Cache2,fast);

%% Shock detection
tic
[q1_shockidx, q2_shockidx, shockidx] = detect_shocks(q1, q2, q1Output, q2Output);
toc
%% Live figure
figLive = figure(3); clf(figLive);
set(figLive, 'Color', 'w', 'Position', [50, 50, 1120, 880]);
liveLayout = tiledlayout(figLive, 2, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
liveViewAngle = [200, 35];
shockMarkerSize = 8;

Q1plot = reshape(interp_helper_fast(q1, interp, PlotCache1, fast), size(xp));
Q2plot = reshape(interp_helper_fast(q2, interp, PlotCache2, fast), size(xp));

axQ1 = nexttile(liveLayout, 1);
LplotQ1 = surf(axQ1, xp, yp, zp, Q1plot, 'EdgeColor', 'none');
setup_surface_axes(axQ1, liveViewAngle);
colorbar(axQ1);
title(axQ1, sprintf('q1 at t = %.6g, step = %d', 0, 0));

axQ2 = nexttile(liveLayout, 2);
LplotQ2 = surf(axQ2, xp, yp, zp, Q2plot, 'EdgeColor', 'none');
setup_surface_axes(axQ2, liveViewAngle);
colorbar(axQ2);
title(axQ2, sprintf('q2 at t = %.6g, step = %d', 0, 0));

axShock = nexttile(liveLayout, 3, [1 2]);
if isempty(shockidx)
    LplotShock = scatter3(axShock, nan, nan, nan, shockMarkerSize, 'k', 'filled');
else
    LplotShock = scatter3(axShock, cpxg(shockidx), cpyg(shockidx), cpzg(shockidx), ...
        shockMarkerSize, 'k', 'filled');
end
setup_surface_axes(axShock, liveViewAngle);
xlim(axShock, [-1.6, 1.6]);
ylim(axShock, [-1.6, 1.6]);
zlim(axShock, [-0.6, 0.6]);
title(axShock, sprintf('union shock locations at t = %.6g, count = %d', ...
    0, numel(shockidx)));

colormap(figLive, jet);
drawnow();

if stopinit == 1
    return
end

%% Time-stepping for the equation
disp('Starting time-stepping');
t = 0; kt = 1;

%% Save setup, following APcpWENO_3D_fast.m
saveEvery = 10;
saveBaseDir = fullfile(fileparts(mfilename('fullpath')), 'Output');
saveDir = fullfile(saveBaseDir, ...
    ['APcpWENO_3D_', surface, '_', fluxcase, '_', caseC, '_', WENO, '_', interp]);

if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

metaFile = fullfile(saveDir, 'meta.mat');
save(metaFile, ...
    'xp', 'yp', 'zp', ...
    'cpxg', 'cpyg', 'cpzg', ...
    'xg', 'yg', 'zg', ...
    'surface', 'fluxcase', 'caseC', 'nameC', ...
    'WENO', 'wenoweight', 'interp', 'dx', 'T', 'Tf', 'CFL', 'g', ...
    'penalty_fun', 'pp', 'aa', ...
    'shockdetect', 'knnNumber', 'RBFscale', 'nativeNormNu');

if exist('PlotCache1', 'var')
    Q1plot = reshape(interp_helper_fast(q1, interp, PlotCache1, fast), size(xp));
    Q2plot = reshape(interp_helper_fast(q2, interp, PlotCache2, fast), size(xp));
    WPplot = wpfun(Q1plot,Q2plot);
    WMplot = wmfun(Q1plot,Q2plot);
else
    Q1plot = []; Q2plot = []; WPplot = []; WMplot = [];
end

stepFile = fullfile(saveDir, sprintf('step_%06d.mat', 0));
save(stepFile, 't', 'kt', ...
    'q1', 'q2', 'q1Output', 'q2Output', ...
    'wp', 'wm', 'Q1plot', 'Q2plot', 'WPplot', 'WMplot', ...
    'q1_shockidx', 'q2_shockidx', 'shockidx', '-v7.3');
fprintf('Saved initial APcpWENO_3D SWE result to %s\n', stepFile);

while t<Tf
    dt = CFL/(3*(maxspeed(q1,q2)/dx));
    temp_t = t + dt
    if temp_t > Tf
        dt = dt - (temp_t - Tf);
    end

    %% SSPRK(3,3) stage 1
    lambda_penalty_q1 = penalty_parameter;
    lambda_penalty_q2 = penalty_parameter;
    mask_q1 = true(size(lambda_penalty_q1)); mask_q1(q1_shockidx) = false;
    mask_q2 = true(size(lambda_penalty_q2)); mask_q2(q2_shockidx) = false;
    lambda_penalty_q1(mask_q1) = 1;
    lambda_penalty_q2(mask_q2) = 1;

    [rhs1, rhs2] = Fsys(q1,q2);
    q1new = q1 + dt*rhs1;
    q2new = q2 + dt*rhs2;
    q1ext = interp_helper_fast(q1new,interp,Cache1,fast);
    q2ext = interp_helper_fast(q2new,interp,Cache2,fast);
    q1_1 = (1-lambda_penalty_q1).*q1new + lambda_penalty_q1.*q1ext;
    q2_1 = (1-lambda_penalty_q2).*q2new + lambda_penalty_q2.*q2ext;

    %% stage 2
    [rhs1, rhs2] = Fsys(q1_1,q2_1);
    q1new = 0.75*q1 + 0.25*q1_1 + (0.25*dt)*rhs1;
    q2new = 0.75*q2 + 0.25*q2_1 + (0.25*dt)*rhs2;
    q1ext = interp_helper_fast(q1new,interp,Cache1,fast);
    q2ext = interp_helper_fast(q2new,interp,Cache2,fast);
    q1_2 = (1-lambda_penalty_q1).*q1new + lambda_penalty_q1.*q1ext;
    q2_2 = (1-lambda_penalty_q2).*q2new + lambda_penalty_q2.*q2ext;

    %% stage 3
    [rhs1, rhs2] = Fsys(q1_2,q2_2);
    q1new = (1/3)*q1 + (2/3)*q1_2 + ((2/3)*dt)*rhs1;
    q2new = (1/3)*q2 + (2/3)*q2_2 + ((2/3)*dt)*rhs2;
    q1ext = interp_helper_fast(q1new,interp,Cache1,fast);
    q2ext = interp_helper_fast(q2new,interp,Cache2,fast);
    q1 = (1-lambda_penalty_q1).*q1new + lambda_penalty_q1.*q1ext;
    q2 = (1-lambda_penalty_q2).*q2new + lambda_penalty_q2.*q2ext;

    q1Output = interp_helper_fast(q1,interp,Cache1,fast);
    q2Output = interp_helper_fast(q2,interp,Cache2,fast);
    wp = wpfun(q1,q2); wm = wmfun(q1,q2);

    %% Shock detection
    [q1_shockidx, q2_shockidx, shockidx] = detect_shocks(q1, q2, q1Output, q2Output);

    t = t + dt;

    %% Save output
    if (mod(kt, saveEvery) == 0) || (t >= Tf)
        if exist('PlotCache1', 'var')
            Q1plot = reshape(interp_helper_fast(q1, interp, PlotCache1, fast), size(xp));
            Q2plot = reshape(interp_helper_fast(q2, interp, PlotCache2, fast), size(xp));
            WPplot = wpfun(Q1plot,Q2plot);
            WMplot = wmfun(Q1plot,Q2plot);
        else
            Q1plot = []; Q2plot = []; WPplot = []; WMplot = [];
        end

        stepFile = fullfile(saveDir, sprintf('step_%06d.mat', kt));
        save(stepFile, 't', 'kt', ...
            'q1', 'q2', 'q1Output', 'q2Output', ...
            'wp', 'wm', 'Q1plot', 'Q2plot', 'WPplot', 'WMplot', ...
            'q1_shockidx', 'q2_shockidx', 'shockidx', '-v7.3');
        fprintf('Saved APcpWENO_3D SWE result to %s\n', stepFile);
    end

    %% Live plot update
    if ( (mod(kt,plotstep) == 0) || (t >= Tf) )
        Q1plot = reshape(interp_helper_fast(q1, interp, PlotCache1, fast), size(xp));
        Q2plot = reshape(interp_helper_fast(q2, interp, PlotCache2, fast), size(xp));
        if ~isgraphics(LplotQ1) || ~isgraphics(LplotQ2) || ~isgraphics(LplotShock)
            figLive = figure(3); clf(figLive);
            set(figLive, 'Color', 'w', 'Position', [50, 50, 1120, 880]);
            liveLayout = tiledlayout(figLive, 2, 2, ...
                'TileSpacing', 'compact', 'Padding', 'compact');

            axQ1 = nexttile(liveLayout, 1);
            LplotQ1 = surf(axQ1, xp, yp, zp, Q1plot, 'EdgeColor', 'none');
            setup_surface_axes(axQ1, liveViewAngle);
            colorbar(axQ1);

            axQ2 = nexttile(liveLayout, 2);
            LplotQ2 = surf(axQ2, xp, yp, zp, Q2plot, 'EdgeColor', 'none');
            setup_surface_axes(axQ2, liveViewAngle);
            colorbar(axQ2);

            axShock = nexttile(liveLayout, 3, [1 2]);
            LplotShock = scatter3(axShock, nan, nan, nan, shockMarkerSize, 'k', 'filled');
            setup_surface_axes(axShock, liveViewAngle);
            xlim(axShock, [-1.6, 1.6]);
            ylim(axShock, [-1.6, 1.6]);
            zlim(axShock, [-0.6, 0.6]);
            colormap(figLive, jet);
        end
        set(LplotQ1, 'CData', Q1plot);
        set(LplotQ2, 'CData', Q2plot);

        if isempty(shockidx)
            set(LplotShock, 'XData', nan, 'YData', nan, 'ZData', nan);
        else
            set(LplotShock, ...
                'XData', cpxg(shockidx), ...
                'YData', cpyg(shockidx), ...
                'ZData', cpzg(shockidx));
        end

        title(axQ1, sprintf('q1 at t = %.6g, step = %d, shock = %d', ...
            t, kt, numel(q1_shockidx)));
        title(axQ2, sprintf('q2 at t = %.6g, step = %d, shock = %d', ...
            t, kt, numel(q2_shockidx)));
        title(axShock, sprintf('union shock locations at t = %.6g, count = %d', ...
            t, numel(shockidx)));

        drawnow limitrate;
    end
    kt = kt+1;
end

%% Helper functions
    function u_interp = interp_helper_fast(u_in, interp_method, cache_in, fastOpt)
        switch interp_method
            case 'Lagrange'
                u_interp = cache_in*u_in;
            case 'WENO'
                u_interp = weno6_interp(cache_in, u_in);
            case 'ENO'
                if fastOpt.useFastENO && isfield(fastOpt, 'useFastENOIndex') && fastOpt.useFastENOIndex
                    u_interp = eno5_interp_fast_index(cache_in, u_in);
                elseif fastOpt.useFastENO
                    u_interp = eno5_interp_fast(cache_in, u_in);
                else
                    u_interp = eno5_interp(cache_in, u_in);
                end
            otherwise
                error('Check your interp method')
        end
    end

    function [q1_idx, q2_idx, union_idx] = detect_shocks(q1_in, q2_in, q1_out, q2_out)
        switch shockdetect
            case "m_sweep"
                if fast.useFastShockDetector
                    q1_idx = detectShockIndicesCached_fast(q1_out, nativeNormCache, ...
                        struct('BatchColumns', fast.detectorBatchColumns));
                    q2_idx = detectShockIndicesCached_fast(q2_out, nativeNormCache, ...
                        struct('BatchColumns', fast.detectorBatchColumns));
                else
                    q1_idx = detectShockIndicesCached(q1_out, nativeNormCache);
                    q2_idx = detectShockIndicesCached(q2_out, nativeNormCache);
                end
                union_idx = union(q1_idx, q2_idx);
                q1_idx = union_idx;
                q2_idx = union_idx;
            case "conserve"
                [q1_idx, ~] = shockdetect_conserve_3D(q1_in,q1_out,NE,NW,NN,NS,NU,ND,dx,penalty_parameter);
                [q2_idx, ~] = shockdetect_conserve_3D(q2_in,q2_out,NE,NW,NN,NS,NU,ND,dx,penalty_parameter);
                union_idx = union(q1_idx, q2_idx);
                q1_idx = union_idx;
                q2_idx = union_idx;
            case "off"
                q1_idx = 1:length(q1_in);
                q2_idx = q1_idx;
                union_idx = q1_idx;
            otherwise
                error('no such shock detection method')
        end
    end

    function setup_surface_axes(ax, viewAngle)
        axis(ax, 'equal');
        grid(ax, 'on');
        shading(ax, 'interp');
        xlabel(ax, 'x'); ylabel(ax, 'y'); zlabel(ax, 'z');
        view(ax, viewAngle);
        set(ax, 'FontSize', 13);
    end

    function [rhs_q1, rhs_q2] = Fsys(q1_in,q2_in)
        switch fluxcase
            case {'reduced_swe','reduced_swe_patch','reduced_swe_break'}
                G1 = T.*(q1_in.*q2_in);
                G2 = T.*(0.5*q2_in.^2 + g.*q1_in);
                alpha = c*max(abs(q2_in) + sqrt(g.*q1_in));
                alphax = alpha;
                alphay = alpha;
                alphaz = alpha;
            otherwise
                error('no such flux implementation')
        end

        % Ambient flux components for eqn 1
        f1 = G1.*w1; g1 = G1.*w2; h1 = G1.*w3;
        % Ambient flux components for eqn 2
        switch caseC
            case 'dual'
                f2 = G2.*w4; g2 = G2.*w5; h2 = G2.*w6;
            otherwise
                f2 = G2.*w1; g2 = G2.*w2; h2 = G2.*w3;
        end

        % LF split, eqn 1
        fp1 = 0.5*(f1 + alphax*q1_in);
        fm1 = 0.5*(f1 - alphax*q1_in);
        gp1 = 0.5*(g1 + alphay*q1_in);
        gm1 = 0.5*(g1 - alphay*q1_in);
        hp1 = 0.5*(h1 + alphaz*q1_in);
        hm1 = 0.5*(h1 - alphaz*q1_in);

        % LF split, eqn 2
        fp2 = 0.5*(f2 + alphax*q2_in);
        fm2 = 0.5*(f2 - alphax*q2_in);
        gp2 = 0.5*(g2 + alphay*q2_in);
        gm2 = 0.5*(g2 - alphay*q2_in);
        hp2 = 0.5*(h2 + alphaz*q2_in);
        hm2 = 0.5*(h2 - alphaz*q2_in);

        switch WENO
            case 'WENO5'
                fp1_iph = fd_weno5_1d([NW*(NW*fp1)  NW*fp1  fp1  NE*fp1  NE*(NE*fp1)], opt.wenoeps, wenoweight);
                fm1_iph = fd_weno5_1d([NE*(NE*(NE*fm1))  NE*(NE*fm1)  NE*fm1  fm1  NW*fm1], opt.wenoeps, wenoweight);
                gp1_jph = fd_weno5_1d([NS*(NS*gp1)  NS*gp1  gp1  NN*gp1  NN*(NN*gp1)], opt.wenoeps, wenoweight);
                gm1_jph = fd_weno5_1d([NN*(NN*(NN*gm1))  NN*(NN*gm1)  NN*gm1  gm1  NS*gm1], opt.wenoeps, wenoweight);
                hp1_jph = fd_weno5_1d([ND*(ND*hp1)  ND*hp1  hp1  NU*hp1  NU*(NU*hp1)], opt.wenoeps, wenoweight);
                hm1_jph = fd_weno5_1d([NU*(NU*(NU*hm1))  NU*(NU*hm1)  NU*hm1  hm1  ND*hm1], opt.wenoeps, wenoweight);

                fp2_iph = fd_weno5_1d([NW*(NW*fp2)  NW*fp2  fp2  NE*fp2  NE*(NE*fp2)], opt.wenoeps, wenoweight);
                fm2_iph = fd_weno5_1d([NE*(NE*(NE*fm2))  NE*(NE*fm2)  NE*fm2  fm2  NW*fm2], opt.wenoeps, wenoweight);
                gp2_jph = fd_weno5_1d([NS*(NS*gp2)  NS*gp2  gp2  NN*gp2  NN*(NN*gp2)], opt.wenoeps, wenoweight);
                gm2_jph = fd_weno5_1d([NN*(NN*(NN*gm2))  NN*(NN*gm2)  NN*gm2  gm2  NS*gm2], opt.wenoeps, wenoweight);
                hp2_jph = fd_weno5_1d([ND*(ND*hp2)  ND*hp2  hp2  NU*hp2  NU*(NU*hp2)], opt.wenoeps, wenoweight);
                hm2_jph = fd_weno5_1d([NU*(NU*(NU*hm2))  NU*(NU*hm2)  NU*hm2  hm2  ND*hm2], opt.wenoeps, wenoweight);
            otherwise
                error('Only WENO5 is implemented for this SWE fast solver')
        end

        rhs_q1 = -(Dxb*fp1_iph + Dxb*fm1_iph + ...
            Dyb*gp1_jph + Dyb*gm1_jph + ...
            Dzb*hp1_jph + Dzb*hm1_jph);
        rhs_q2 = -(Dxb*fp2_iph + Dxb*fm2_iph + ...
            Dyb*gp2_jph + Dyb*gm2_jph + ...
            Dzb*hp2_jph + Dzb*hm2_jph);
    end
end
