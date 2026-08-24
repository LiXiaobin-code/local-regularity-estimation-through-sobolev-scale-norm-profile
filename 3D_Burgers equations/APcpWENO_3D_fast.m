%% Solving sHCL on manifold with AP-cp-WENO using TVD-RK3 time-stepping scheme [3D]
function APcpWENO_3D_fast()
%% 补充代码7%%%%%%%%%%%%%%%%%%%%
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
addpath(fullfile(projectRoot, 'cp_matrices'));
addpath(fullfile(projectRoot, 'surfaces'));
%%%%%%%%%%%%%%%%%%%%%%%%%%%

% % Include the cp_matrices folder (edit as appropriate)
% addpath('.../cp_matrices');
% 
% % add functions for finding the closest points
% addpath('.../surfaces');

% This example solves the Burgers equation on a 3D sphere
dx = 0.025;                  % grid size
r = 1;                      % radius of circle

surface = 'Torus';          % Torus need dx <= 0.05
fluxcase = 'Burgerssin';    % Type of flux
caseC = '1n10';              % Directional vector V
T = r;                      % speed factor
c = 1;                      % LF diffusion parameter
Tf = 12; %(pi-2*pi/6)/0.5; %2*(pi-pi/4);      % final Time
CFL = 0.45;                 % CFL condition
plotstep = 10; stopinit = 0; plotN = 300;

penalty_fun = 'exp'; %power seems best with pp = 3, exp best with pp = 6
pp = 7; aa = 32;

opt = [];
opt.wenoeps = 1e-12;     % Share the same eps if WENO is used
%% Flux reconstruction scheme
WENO = 'WENO5';         % WENO5, WENO3, upwind1
wenoweight = -10;        % 10: ideal weight, -10: WENO-JS, -20: WENO-Z
%% cp extension scheme
interp = 'ENO';        % WENO: WENO5/ENO3 interpolation, ENO: ENO5 interpolation, Lagrange: Barycentric Lagrange interpolation
opt.forceWeights = -10;  % 10: ideal weight, -10: smoothness indicator, -11: ENO3

%% 补充代码3%%%%%%%%%%%%%%%%%%%%
shockdetect = "m_sweep";
knnNumber = 50;
RBFscale = 3.0;
nativeNormNu = [0.1, 3.0, 4.0];
%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% 补充代码fast1%%%%%%%%%%%%%%%%%%%%
fast = struct();
fast.useFastShockDetector = true;
fast.detectorBatchColumns = 4096;
fast.useFastENO = true;
fast.useFastENOIndex = true;
fast.useCacheFile = true;
fast.cacheRoot = fullfile(projectRoot, 'Output', 'cache');
fast.useDistanceMatrixGrouping = true;
fast.distanceTolerance = 1e-12;

%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Find closest points on the surface
switch surface
    case 'Sphere'
        %% Grid in embedding space
        x1d = (-r-1:dx:r+1)'; y1d = x1d; z1d = x1d;
        [xx, yy, zz] = meshgrid(x1d, y1d, z1d);
        %% Plotting grid of Sphere
        [xp,yp,zp] = paramSphere(plotN-1);
        xp1 = xp(:); yp1 = yp(:); zp1 = zp(:);
        %% Closest points to circle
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

%% Banding: do calculation in a narrow band around the circle
dim = 3;
p = 5;          % interp degree (5 for WENO6 interp, 3 for WENO4 interp)
opStenRad = 3;  % the stencil radius of the spatial disc scheme

% "band" is a vector of the indices of the points in the computation
% band.  The formula for bw is found in [Ruuth & Merriman 2008] and
% the 1.0001 is a safety factor.
% For weno, see the figure in [Macdonald & Ruuth 2008]
bw = 1.0001*sqrt((dim-1)*((p+1)/2)^2 + ((opStenRad+(p+1)/2)^2));
band = find(abs(dist) <= bw*dx); band = unique(band);

% store closest points in the band;
cpxg = cpxg(band); cpyg = cpyg(band); cpzg = cpzg(band);
xg = xx(band); yg = yy(band); zg = zz(band);
dist = dist(band); dist = abs(dist);
switch penalty_fun
    case 'power'
        penalty_parameter = (dist./max(dist)).^pp; % simple power function
    case 'exp'
        penalty_parameter = 1 - exp(-aa*(dist./max(dist)).^pp);
    case 'step'
        penalty_parameter = ( dist <= 4*dx ).*0 + ( dist > 4*dx ).*1;
    case 'one'
        penalty_parameter = ones(size(xg));
    case 'zero'
        penalty_parameter = zeros(size(xg));
end

%% Function u in the embedding space
% u is a function defined on the grid
[th, phi, ~] = cart2sph(xg,yg,zg);
th(th<0) = 2*pi + th(th<0); % translate to Fortran range
[th,sortidx] = sort(th); phi = phi(sortidx);
cpxg = cpxg(sortidx); cpyg = cpyg(sortidx); cpzg = cpzg(sortidx);
xg = xg(sortidx); yg = yg(sortidx); zg = zg(sortidx);
band = band(sortidx); dist = dist(sortidx);
penalty_parameter = penalty_parameter(sortidx);

%% 补充代码4%%%%%%%%%%%%%%%%%%%%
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Initial condition
switch fluxcase
    case 'Advection'
        a = 1; b = 0; s = 1;
        uex = @(th) ( (mod(th,2*pi) >= start) & (mod(th,2*pi) < start+pi/2) ).*a + ...
            ( (mod(th,2*pi) < start) | (mod(th,2*pi) >= start+pi/2) ).*b;
    case 'Burgers'
        start = pi/2;              % shock start position
        a = 1; b = 0; s = r*(a+b)/2;
        uex = @(th) ( (mod(th,2*pi) >= start) & (mod(th,2*pi) < start+pi/2) ).*a + ...
            ( (mod(th,2*pi) < start) | (mod(th,2*pi) >= start+pi/2) ).*b;
        start = pi;
    case 'Burgerssin'
        start = pi/2;              % shock start position
        a = 1; b = 0; s = r*(a+b)/2;
        uex = @(th) sin(th) + 0.5;
    case 'Burgerssinhighf'
        start = pi/2;              % shock start position
        a = 1; b = 0; s = r*(a+b)/2;
        uex = @(th) sin(4*th) + 0.5;
    case 'Burgersstephighf'
        N = 6; start = 2*pi/N;
        a = 1; b = 0; s = r*(a+b)/2;
        k = @(th) floor(th / (2*pi/N));
        % Alternate: even k -> 1, odd k -> 0
        uex = @(th) double(mod(k(th), 2) == 0);
    case 'Burgersold'
        start = pi/4;              % shock start position
        a = 0; b = 1; s = r*(a+b)/2;
        uex = @(th) ( (mod(th,2*pi) >= start) & (mod(th,2*pi) < start+pi) ).*a + ...
            ( (mod(th,2*pi) < start) | (mod(th,2*pi) >= start+pi) ).*b;
    case 'Test'
        N = 4; start = 2*pi/N;
        a = 1; b = 0; s = r*(a+b)/2;
        k = @(th) floor(th / (2*pi/N));
        % Alternate: even k -> 1, odd k -> 0
        uex = @(th) double(mod(k(th), 2) == 0);
        uex = @(th) (th<pi).*uex(th) + (th>=pi).*10.*uex(th);
    otherwise
        error('no such flux implementation')
end
u = uex(th);

%% Construct an interpolation matrix for closest point extension
disp('Constructing interpolation and laplacian matrices');

%% Create differentiation matrices
[Dxb,~, Dyb,~, Dzb,~] = firstderiv_upw1_3d_matrices(x1d,y1d,z1d, band);

%% Define F for G.C. condition
n = [xg,yg,zg]./vecnorm([xg,yg,zg],2,2); % for sphere
ONE = ones(size(xg)); ZERO = zeros(size(xg));
switch caseC
    case '001'
        C = [ZERO ZERO ONE]; nameC = '[0 0 1]';
    case '002'
        C = [ZERO ZERO 2*ONE]; nameC = '[0 0 2]';
    case '005'
        C = [ZERO ZERO 5*ONE]; nameC = '[0 0 5]';
    case '0s1'
        C = [ZERO s*ONE ONE]; nameC = '[0 s 1]';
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
        C = [ONE -ONE ZERO];nameC = '[1 -1 0]';
    case '110'
        C = [ONE ONE ZERO];nameC = '[1 1 0]';
    case '1pi0'
        C = [ONE pi*ONE ZERO];nameC = '[1 pi 0]';
    otherwise
        error('no such C')
end
TVF = cross(n,C,2);
w1 = TVF(:,1); w2 = TVF(:,2); w3 = TVF(:,3);

cp.dim = 3; cp.x1d = x1d; cp.y1d = y1d; cp.z1d = z1d;
cp.band = band; cp.cpx = cpxg; cp.cpy = cpyg; cp.cpz = cpzg;
% notation: Neighbour East = "NE", etc
[NE, NW, NN, NS, NU, ND] = neighbourMatrices(cp, cp.band, cp.band);
switch interp
    case 'Lagrange'
        Cache = interp2_matrix(x1d, y1d, cpxg, cpyg, p, band);
    case 'WENO'
        % weno interpolation can cache data for better performance:
        Cache = weno6_interp(cp, u, [cp.cpx cp.cpy cp.cpz], true, opt);
        PlotCache = weno6_interp(cp, u, [xp1 yp1 zp1], true, opt);
    case 'ENO'
        if fast.useFastENO && isfield(fast, 'useFastENOIndex') && fast.useFastENOIndex
            Cache = eno5_interp_fast_index(cp,u,[cp.cpx cp.cpy cp.cpz], true);
            PlotCache = eno5_interp_fast_index(cp, u, [xp1 yp1 zp1], true);
        elseif fast.useFastENO
            Cache = eno5_interp_fast(cp,u,[cp.cpx cp.cpy cp.cpz], true);
            PlotCache = eno5_interp_fast(cp, u, [xp1 yp1 zp1], true);
        else
            Cache = eno5_interp(cp,u,[cp.cpx cp.cpy cp.cpz], true);
            PlotCache = eno5_interp(cp, u, [xp1 yp1 zp1], true);
        end
end
uOutput = interp_helper_fast(u,interp,Cache,fast);

%% 补充代码5%%%%%%%%%%%%%%%%%%%%
switch shockdetect
    case "m_sweep"
        if fast.useFastShockDetector
            shockidx = detectShockIndicesCached_fast(uOutput, nativeNormCache, ...
                struct('BatchColumns', fast.detectorBatchColumns));
        else
            shockidx = detectShockIndicesCached(uOutput, nativeNormCache);
        end
    case "conserve"
        [shockidx, ~] = shockdetect_conserve_3D(u,uOutput,NE,NW,NN,NS,NU,ND,dx,penalty_parameter);
    otherwise
        error('no such shock detection method')
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% 补充代码8%%%%%%%%%%%%%%%%%%%%
figLive = figure(3); clf(figLive);
set(figLive, 'Color', 'w', 'Position', [50, 50, 1120, 520]);
liveLayout = tiledlayout(figLive, 1, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
liveViewAngle = [200, 35];
shockMarkerSize = 8;

uSurf = reshape(interp_helper_fast(u, interp, PlotCache, fast), size(xp));

axSolution = nexttile(liveLayout, 1);
Lplot3 = surf(axSolution, xp, yp, zp, uSurf, 'EdgeColor', 'none');
axis(axSolution, 'equal');
grid(axSolution, 'on');
shading(axSolution, 'interp');
xlabel(axSolution, 'x'); ylabel(axSolution, 'y'); zlabel(axSolution, 'z');
view(axSolution, liveViewAngle);
colorbar(axSolution);
set(axSolution, 'FontSize', 13);
title(axSolution, sprintf('solution at t = %.6g, step = %d, shock = %d', ...
    0, 0, numel(shockidx)));

axShock = nexttile(liveLayout, 2);
if isempty(shockidx)
    LplotShock = scatter3(axShock, nan, nan, nan, shockMarkerSize, 'k', 'filled');
else
    LplotShock = scatter3(axShock, cpxg(shockidx), cpyg(shockidx), cpzg(shockidx), ...
        shockMarkerSize, 'k', 'filled');
end
axis(axShock, 'equal');
grid(axShock, 'on');
xlabel(axShock, 'x'); ylabel(axShock, 'y'); zlabel(axShock, 'z');
view(axShock, liveViewAngle);
xlim(axShock, [-1.6, 1.6]);
ylim(axShock, [-1.6, 1.6]);
zlim(axShock, [-0.6, 0.6]);
set(axShock, 'FontSize', 13);
title(axShock, sprintf('shock locations at t = %.6g, count = %d', ...
    0, numel(shockidx)));

colormap(figLive, jet);
drawnow();
%%%%%%%%%%%%%%%%%%%%%%%%%%%

if stopinit == 1
    return
end

%% Time-stepping for the equation
disp('Starting time-stepping');
t = 0; kt = 1;

%% 补充代码1%%%%%%%%%%%%%%%%%%%%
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
    'WENO', 'wenoweight', 'interp', 'dx', 'Tf', 'CFL', ...
    'penalty_fun', 'pp', 'aa', ...
    'shockdetect', 'knnNumber', 'RBFscale', 'nativeNormNu');

if exist('PlotCache', 'var')
    Uplot = reshape(interp_helper_fast(u, interp, PlotCache, fast), size(xp));
else
    Uplot = [];
end

stepFile = fullfile(saveDir, sprintf('step_%06d.mat', 0));
save(stepFile, 't', 'kt', 'u', 'uOutput', 'Uplot', 'shockidx', '-v7.3');
fprintf('Saved initial APcpWENO_3D result to %s\n', stepFile);
%%%%%%%%%%%%%%%%%%%%%%%%%%%

while t<Tf
    dt = CFL/(3*(max(u)/dx));
    temp_t = t + dt
    if temp_t > Tf
        dt = dt - (temp_t - Tf);
    end
    %% SSPRK(3,3) stage 1
    lambda_penalty = penalty_parameter; % reset every stage
    rhs = F(u);
    unew = u + dt*rhs;
    uext = interp_helper_fast(unew,interp,Cache,fast);
    mask = true(size(lambda_penalty)); mask(shockidx) = false;
    lambda_penalty(mask) = 1;
    u1 = (1-lambda_penalty).*unew + lambda_penalty.*uext;
    %% stage 2
    rhs = F(u1);
    unew = 0.75*u + 0.25*u1 + (0.25*dt)*rhs;
    uext = interp_helper_fast(unew,interp,Cache,fast);
    u2 = (1-lambda_penalty).*unew + lambda_penalty.*uext;
    %% stage 3
    rhs = F(u2);
    unew = (1/3)*u + (2/3)*u2 + ((2/3)*dt)*rhs;
    uext = interp_helper_fast(unew,interp,Cache,fast);
    u = (1-lambda_penalty).*unew + lambda_penalty.*uext;
    uOutput = interp_helper_fast(u,interp,Cache,fast);

    %% 补充代码6%%%%%%%%%%%%%%%%%%%%
    switch shockdetect
        case "m_sweep"
            if fast.useFastShockDetector
                shockidx = detectShockIndicesCached_fast(uOutput, nativeNormCache, ...
                    struct('BatchColumns', fast.detectorBatchColumns));
            else
                shockidx = detectShockIndicesCached(uOutput, nativeNormCache);
            end
        case "conserve"
            [shockidx, ~] = shockdetect_conserve_3D(u,uOutput,NE,NW,NN,NS,NU,ND,dx,penalty_parameter);
        otherwise
            error('no such shock detection method')
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%

    t = t + dt;

    %% 补充代码2%%%%%%%%%%%%%%%%%%%%
    if (mod(kt, saveEvery) == 0) || (t >= Tf)
        if exist('PlotCache', 'var')
            Uplot = reshape(interp_helper_fast(u, interp, PlotCache, fast), size(xp));
        else
            Uplot = [];
        end

        stepFile = fullfile(saveDir, sprintf('step_%06d.mat', kt));
        save(stepFile, 't', 'kt', 'u', 'uOutput', 'Uplot', 'shockidx', '-v7.3');
        fprintf('Saved APcpWENO_3D result to %s\n', stepFile);
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%

    %% 补充代码9%%%%%%%%%%%%%%%%%%%%
    if ( (mod(kt,plotstep) == 0) || (t >= Tf) )
        uSurf = reshape(interp_helper_fast(u, interp, PlotCache, fast), size(xp));
        if ~isgraphics(Lplot3) || ~isgraphics(LplotShock)
            figLive = figure(3); clf(figLive);
            set(figLive, 'Color', 'w', 'Position', [50, 50, 1120, 520]);
            liveLayout = tiledlayout(figLive, 1, 2, ...
                'TileSpacing', 'compact', 'Padding', 'compact');

            axSolution = nexttile(liveLayout, 1);
            Lplot3 = surf(axSolution, xp, yp, zp, uSurf, 'EdgeColor', 'none');
            axis(axSolution, 'equal');
            grid(axSolution, 'on');
            shading(axSolution, 'interp');
            xlabel(axSolution, 'x'); ylabel(axSolution, 'y'); zlabel(axSolution, 'z');
            view(axSolution, liveViewAngle);
            colorbar(axSolution);
            set(axSolution, 'FontSize', 13);

            axShock = nexttile(liveLayout, 2);
            LplotShock = scatter3(axShock, nan, nan, nan, shockMarkerSize, 'k', 'filled');
            axis(axShock, 'equal');
            grid(axShock, 'on');
            xlabel(axShock, 'x'); ylabel(axShock, 'y'); zlabel(axShock, 'z');
            view(axShock, liveViewAngle);
            xlim(axShock, [-1.6, 1.6]);
            ylim(axShock, [-1.6, 1.6]);
            zlim(axShock, [-0.6, 0.6]);
            set(axShock, 'FontSize', 13);
            colormap(figLive, jet);
        end
        set(Lplot3, 'CData', uSurf);

        if isempty(shockidx)
            set(LplotShock, 'XData', nan, 'YData', nan, 'ZData', nan);
        else
            set(LplotShock, ...
                'XData', cpxg(shockidx), ...
                'YData', cpyg(shockidx), ...
                'ZData', cpzg(shockidx));
        end

        title(axSolution, sprintf('solution at t = %.6g, step = %d, shock = %d', ...
            t, kt, numel(shockidx)));
        title(axShock, sprintf('shock locations at t = %.6g, count = %d', ...
            t, numel(shockidx)));

        drawnow limitrate;
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    kt = kt+1;
end

%% Helper function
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

    function rhs = F(u)
        switch fluxcase
            case 'Advection'
                scalar_flux = T.*u;  % Burgers
                alphax = c; % Lax-Friedrichs flux splitting
                alphay = c;
                alphaz = c;
            case {'Burgers','Burgersold','Burgerssin','Burgerssinhighf','Burgersstephighf','Test'}
                scalar_flux = T.*(u.^2/2);  % Burgers
                alphax = c*max(abs(u)); % Lax-Friedrichs flux splitting
                alphay = c*max(abs(u));
                alphaz = c*max(abs(u));
            case 'TF'
                scalar_flux = T.*(u.*(1-u));  % Traffic Flow
                % Lax-Friedrichs flux splitting
                alphax = c*max(abs(1-2*u)); % Lax-Friedrichs flux splitting
                alphay = c*max(abs(1-2*u));
                alphaz = c*max(abs(1-2*u));
            case 'BL'
                scalar_flux = T.*(4*u.^2./(4*u.^2+(1-u).^2));  % BL
                alphax = c*max(abs(2/(1-u).^(3))); % Lax-Friedrichs flux splitting
                alphay = c*max(abs(2/(1-u).^(3)));
                alphaz = c*max(abs(2/(1-u).^(3)));
            otherwise
                error('no such flux implementation')
        end
        f = scalar_flux.*w1;  % find the components
        g = scalar_flux.*w2;
        h = scalar_flux.*w3;

        % split intp f^{+} and f^{-}
        fp = 1/2*(f + alphax*u);
        fm = 1/2*(f - alphax*u);
        gp = 1/2*(g + alphay*u);
        gm = 1/2*(g - alphay*u);
        hp = 1/2*(h + alphaz*u);
        hm = 1/2*(h - alphaz*u);

        %% Reconstruction of cell-edge values
        % notation: f^{p}_{i+1/2} = fp_iph
        switch WENO
            case 'WENO5'
                % HCL WENO5
                fp_iph = fd_weno5_1d( [NW*(NW*fp)  NW*fp  fp  NE*fp  NE*(NE*fp)], opt.wenoeps, wenoweight );
                fm_iph = fd_weno5_1d( [NE*(NE*(NE*fm))  NE*(NE*fm)  NE*fm  fm  NW*fm], opt.wenoeps, wenoweight );
                gp_jph = fd_weno5_1d( [NS*(NS*gp)  NS*gp  gp  NN*gp  NN*(NN*gp)], opt.wenoeps, wenoweight );
                gm_jph = fd_weno5_1d( [NN*(NN*(NN*gm))  NN*(NN*gm)  NN*gm  gm  NS*gm], opt.wenoeps, wenoweight );
                hp_jph = fd_weno5_1d( [ND*(ND*hp)  ND*hp  hp  NU*hp  NU*(NU*hp)], opt.wenoeps, wenoweight );
                hm_jph = fd_weno5_1d( [NU*(NU*(NU*hm))  NU*(NU*hm)  NU*hm  hm  ND*hm], opt.wenoeps, wenoweight );
            case 'WENO3'
                % HCL WENO3
                fp_iph = fd_weno3_1d( [NW*fp  fp  NE*fp ], opt.wenoeps );
                fm_iph = fd_weno3_1d( [NE*(NE*fm)  NE*fm  fm], opt.wenoeps );
                gp_jph = fd_weno3_1d( [NS*gp  gp  NN*gp], opt.wenoeps );
                gm_jph = fd_weno3_1d( [NN*(NN*gm)  NN*gm  gm], opt.wenoeps );
                hp_jph = fd_weno3_1d( [ND*gp  gp  NU*gp], opt.wenoeps );
                hm_jph = fd_weno3_1d( [NU*(NU*gm)  NU*gm  gm], opt.wenoeps );
            case 'upwind1'
                % first-order upwinding
                fp_iph = fp;
                fm_iph = NE*fm;
                gp_jph = gp;
                gm_jph = NN*gm;
                hp_jph = hp;
                hm_jph = NU*hm;
        end
        % numerical flux differencing
        rhs = - ( ...
            Dxb*fp_iph + Dxb*fm_iph + ...
            Dyb*gp_jph + Dyb*gm_jph + ...
            Dzb*hp_jph + Dzb*hm_jph ...
            );
    end
end
