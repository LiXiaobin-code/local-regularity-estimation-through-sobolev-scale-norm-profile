%% demo_AMSS3D_10000.m
% AMSS-3D: Admissible Multi-directional Stencil Shift in 3D
% Test with 10000 scattered points.
%
% Target test function:
%   f(x,y,z) = 1_{x>0} + 0.05 sin(2*pi*y) cos(2*pi*z)
%
% The discontinuity is the plane x = 0.
%
% Requirements:
%   Statistics and Machine Learning Toolbox: knnsearch, KDTreeSearcher
%   MATLAB built-ins: convhulln, besselk

clear; clc; close all;

%% =======================
%  1. Parameters
% ========================

rng(1);

N = 10000;          % number of scattered data points
d = 3;

nStencil = 50;      % local stencil size
nCore    = 30;      % core size for convex hull admissibility

mMax  = 5.0;
delta = 0.5;
m1 = mMax - delta;
m2 = mMax;

epsShape = 1.0;     % Matern shape parameter

% Smoothness threshold in 3D:
% reliable k-th derivative requires s > k + d/2 = k + 1.5
kDerivative = 2;    % test for Laplacian / second derivative reliability
sThreshold = kDerivative + d/2;

% Stencil shift parameters
shiftRadiiRatio = [0, 0.20, 0.35, 0.50];
cSafe = 0.60;       % admissibility margin; if too strict, try 0.4 or 0.5
maxDirections = 40; % cap directions for speed

% Smooth-slope threshold
% If tail slope is much smaller than worst-case slope, classify as smooth.
smoothSlopeRatio = 0.25;

% Only apply expensive AMSS shift to low-regularity candidates
useScreening = true;

fprintf('AMSS-3D test with N = %d points\n', N);
fprintf('m1 = %.2f, m2 = %.2f, nStencil = %d\n', m1, m2, nStencil);

%% =======================
%  2. Generate 3D scattered data
% ========================

% Uniform random points in [-1,1]^3
X = 2 * rand(N, 3) - 1;

% Test function with jump plane x = 0
Y = double(X(:,1) > 0) + 0.05 * sin(2*pi*X(:,2)) .* cos(2*pi*X(:,3));

% Evaluation points: here we use the same points
Z = X;
NZ = size(Z,1);

% KD-tree for nearest neighbor search
Mdl = KDTreeSearcher(X);

%% =======================
%  3. Baseline: no-shift estimate
% ========================

sCenter = zeros(NZ,1);
logEtaCenter = zeros(NZ,2);
slopeCenter = zeros(NZ,1);
qLocal = zeros(NZ,1);

fprintf('\nComputing center-stencil estimates...\n');
tic;

for iz = 1:NZ
    z = Z(iz,:);
    idx = knnsearch(Mdl, z, 'K', nStencil);

    Xloc = X(idx,:);
    Yloc = Y(idx);

    qEff = localSpacingRobust(Xloc);
    qLocal(iz) = qEff;

    [eta1, ok1] = nativeNormEta(Xloc, Yloc, m1, epsShape, d);
    [eta2, ok2] = nativeNormEta(Xloc, Yloc, m2, epsShape, d);

    if ~(ok1 && ok2)
        sCenter(iz) = 0;
        logEtaCenter(iz,:) = [NaN, NaN];
        slopeCenter(iz) = Inf;
        continue;
    end

    le1 = log(max(eta1, realmin));
    le2 = log(max(eta2, realmin));
    a = (le2 - le1) / (m2 - m1);

    logEtaCenter(iz,:) = [le1, le2];
    slopeCenter(iz) = a;

    wcSlope = worstCaseSlope(qEff);

    sCenter(iz) = twoPointRegularity(le2, a, m2, mMax, wcSlope, smoothSlopeRatio);
end

tCenter = toc;
fprintf('Center estimate done. Time = %.2f sec\n', tCenter);

flagCenter = sCenter <= sThreshold;
fprintf('Low-regularity flagged before shift: %d / %d\n', sum(flagCenter), NZ);

%% =======================
%  4. AMSS-3D shift refinement
% ========================

sAMSS = sCenter;
chosenShiftNorm = zeros(NZ,1);
numCandidatesUsed = zeros(NZ,1);

if useScreening
    targetList = find(flagCenter);
else
    targetList = 1:NZ;
end

fprintf('\nApplying AMSS-3D shift to %d target points...\n', numel(targetList));
tic;

for kk = 1:numel(targetList)
    iz = targetList(kk);
    z = Z(iz,:);

    result = amss3D_onePoint(z, X, Y, Mdl, ...
        nStencil, nCore, m1, m2, mMax, epsShape, d, ...
        shiftRadiiRatio, cSafe, maxDirections, smoothSlopeRatio);

    if result.ok
        sAMSS(iz) = result.sBest;
        chosenShiftNorm(iz) = norm(result.cBest - z);
        numCandidatesUsed(iz) = result.numCandidates;
    end

    if mod(kk, 500) == 0
        fprintf('  refined %d / %d points\n', kk, numel(targetList));
    end
end

tShift = toc;
fprintf('AMSS shift done. Time = %.2f sec\n', tShift);

flagAMSS = sAMSS <= sThreshold;
fprintf('Low-regularity flagged after shift:  %d / %d\n', sum(flagAMSS), NZ);

%% =======================
%  5. Summary
% ========================

fprintf('\n===== Summary =====\n');
fprintf('N points: %d\n', N);
fprintf('Derivative order k = %d\n', kDerivative);
fprintf('3D reliability threshold: s > %.2f\n', sThreshold);
fprintf('Flagged before shift: %d\n', sum(flagCenter));
fprintf('Flagged after shift:  %d\n', sum(flagAMSS));
fprintf('Reduction: %.2f %%\n', 100*(sum(flagCenter)-sum(flagAMSS))/max(sum(flagCenter),1));

%% =======================
%  6. Visualization
% ========================

figure('Name','Original function values');
scatter3(X(:,1), X(:,2), X(:,3), 10, Y, 'filled');
axis equal tight;
xlabel('x'); ylabel('y'); zlabel('z');
title('3D scattered data: f(x,y,z)');
colorbar; view(35,25);

figure('Name','No-shift regularity estimate');
scatter3(Z(:,1), Z(:,2), Z(:,3), 10, sCenter, 'filled');
axis equal tight;
xlabel('x'); ylabel('y'); zlabel('z');
title('No-shift estimate: \tilde{s}_{center}(z)');
colorbar; caxis([0 mMax]); view(35,25);

figure('Name','AMSS-3D regularity estimate');
scatter3(Z(:,1), Z(:,2), Z(:,3), 10, sAMSS, 'filled');
axis equal tight;
xlabel('x'); ylabel('y'); zlabel('z');
title('AMSS-3D estimate: \tilde{s}_{AMSS}(z)');
colorbar; caxis([0 mMax]); view(35,25);

figure('Name','Flagged low-regularity points before/after shift');

subplot(1,2,1);
scatter3(Z(~flagCenter,1), Z(~flagCenter,2), Z(~flagCenter,3), 5, [0.75 0.75 0.75], 'filled'); hold on;
scatter3(Z(flagCenter,1), Z(flagCenter,2), Z(flagCenter,3), 12, 'k', 'filled');
axis equal tight;
xlabel('x'); ylabel('y'); zlabel('z');
title(sprintf('Before shift: %d flagged', sum(flagCenter)));
view(35,25);

subplot(1,2,2);
scatter3(Z(~flagAMSS,1), Z(~flagAMSS,2), Z(~flagAMSS,3), 5, [0.75 0.75 0.75], 'filled'); hold on;
scatter3(Z(flagAMSS,1), Z(flagAMSS,2), Z(flagAMSS,3), 12, 'k', 'filled');
axis equal tight;
xlabel('x'); ylabel('y'); zlabel('z');
title(sprintf('After shift: %d flagged', sum(flagAMSS)));
view(35,25);

figure('Name','Regularity versus x-coordinate');
plot(Z(:,1), sCenter, '.', 'MarkerSize', 6); hold on;
plot(Z(:,1), sAMSS, '.', 'MarkerSize', 6);
yline(sThreshold, '--', 'threshold');
xlabel('x coordinate');
ylabel('estimated regularity');
legend('center stencil', 'AMSS-3D', 'threshold');
title('Estimated regularity vs distance to jump plane x=0');
grid on;

%% ============================================================
%  Local functions
% ============================================================

function result = amss3D_onePoint(z, X, Y, Mdl, ...
    nStencil, nCore, m1, m2, mMax, epsShape, d, ...
    shiftRadiiRatio, cSafe, maxDirections, smoothSlopeRatio)

    result.ok = false;
    result.sBest = -Inf;
    result.cBest = z;
    result.numCandidates = 0;

    idx0 = knnsearch(Mdl, z, 'K', nStencil);
    X0 = X(idx0,:);
    rho = max(vecnorm(X0 - z, 2, 2));
    qEff0 = localSpacingRobust(X0);

    idxCore0 = knnsearch(Mdl, z, 'K', nCore);
    C0 = X(idxCore0,:);

    V = candidateDirections3D(z, C0, maxDirections);

    if isempty(V)
        return;
    end

    bestShift = Inf;

    for iv = 1:size(V,1)
        v = V(iv,:);
        nv = norm(v);
        if nv < 1e-14
            continue;
        end
        v = v / nv;

        for rr = 1:numel(shiftRadiiRatio)
            r = shiftRadiiRatio(rr) * rho;
            c = z + r * v;

            idx = knnsearch(Mdl, c, 'K', nStencil);
            Xloc = X(idx,:);
            Yloc = Y(idx);

            idxCore = knnsearch(Mdl, c, 'K', nCore);
            Cloc = X(idxCore,:);

            [inside, margin] = insideConvexHullMargin3D(z, Cloc);

            if ~inside
                continue;
            end

            if margin < cSafe * qEff0
                continue;
            end

            [eta1, ok1] = nativeNormEta(Xloc, Yloc, m1, epsShape, d);
            [eta2, ok2] = nativeNormEta(Xloc, Yloc, m2, epsShape, d);

            if ~(ok1 && ok2)
                continue;
            end

            le2 = log(max(eta2, realmin));
            a = (log(max(eta2, realmin)) - log(max(eta1, realmin))) / (m2 - m1);

            qEff = localSpacingRobust(Xloc);
            wcSlope = worstCaseSlope(qEff);

            sCand = twoPointRegularity(le2, a, m2, mMax, wcSlope, smoothSlopeRatio);

            result.numCandidates = result.numCandidates + 1;

            % Select maximum regularity.
            % Tie-breaker: smaller shift distance.
            if (sCand > result.sBest + 1e-10) || ...
               (abs(sCand - result.sBest) <= 1e-10 && r < bestShift)
                result.sBest = sCand;
                result.cBest = c;
                bestShift = r;
                result.ok = true;
            end
        end
    end
end

function V = candidateDirections3D(z, C, maxDirections)
    V = [];

    if size(C,1) < 4
        return;
    end

    % Remove nearly duplicate points
    C = unique(round(C,12), 'rows');

    if size(C,1) < 4
        return;
    end

    % Convex hull
    try
        F = convhulln(C);
    catch
        return;
    end

    % 1. Vertex directions
    Dv = C - z;
    nv = vecnorm(Dv, 2, 2);
    keep = nv > 1e-12;
    Dv = Dv(keep,:) ./ nv(keep);

    % 2. Face normals
    Nf = zeros(size(F,1)*2, 3);
    cnt = 0;
    centroid = mean(C,1);

    for i = 1:size(F,1)
        a = C(F(i,1),:);
        b = C(F(i,2),:);
        c = C(F(i,3),:);

        n = cross(b-a, c-a);
        nn = norm(n);

        if nn < 1e-14
            continue;
        end

        n = n / nn;

        % Try to orient outward using centroid
        if dot(n, centroid - a) > 0
            n = -n;
        end

        cnt = cnt + 1;
        Nf(cnt,:) = n;

        cnt = cnt + 1;
        Nf(cnt,:) = -n; % include both signs for robustness
    end

    Nf = Nf(1:cnt,:);

    V = [Dv; Nf];

    % Remove duplicate-like directions
    V = unique(round(V,6), 'rows');

    % Cap number of directions for speed
    if size(V,1) > maxDirections
        % Prefer directions with larger absolute x-component in this demo,
        % because the true jump plane is x=0.
        % In real data, replace this with uniform subsampling or PCA ranking.
        [~, order] = sort(abs(V(:,1)), 'descend');
        V = V(order(1:maxDirections),:);
    end
end

function [inside, margin] = insideConvexHullMargin3D(z, C)
    inside = false;
    margin = -Inf;

    if size(C,1) < 4
        return;
    end

    C = unique(round(C,12), 'rows');

    if size(C,1) < 4
        return;
    end

    try
        F = convhulln(C);
    catch
        return;
    end

    centroid = mean(C,1);
    signedDist = zeros(size(F,1),1);

    for i = 1:size(F,1)
        a = C(F(i,1),:);
        b = C(F(i,2),:);
        c = C(F(i,3),:);

        n = cross(b-a, c-a);
        nn = norm(n);

        if nn < 1e-14
            signedDist(i) = Inf;
            continue;
        end

        n = n / nn;

        % Orient outward: centroid must be inside, so dot(n, centroid-a) <= 0
        if dot(n, centroid - a) > 0
            n = -n;
        end

        signedDist(i) = dot(n, z - a);
    end

    tol = 1e-10;

    % Inside means signed distance to every outward plane <= 0
    inside = all(signedDist <= tol);

    if inside
        % Distance to boundary is min negative signed distance
        margin = min(-signedDist);
    else
        margin = -Inf;
    end
end

function sHat = twoPointRegularity(logEta2, slope, m2, mMax, wcSlope, smoothSlopeRatio)
    if ~isfinite(slope) || slope <= 1e-12
        sHat = mMax;
        return;
    end

    % Smooth tail: slope much smaller than worst-case growth
    if slope < smoothSlopeRatio * wcSlope
        sHat = mMax;
    else
        sHat = m2 - logEta2 / slope;
        sHat = max(0, min(mMax, sHat));
    end
end

function wc = worstCaseSlope(qEff)
    % Worst-case log-profile slope is approximately log(1/q).
    qEff = max(qEff, 1e-12);
    wc = max(log(1/qEff), 1e-6);
end

function qEff = localSpacingRobust(Xloc)
    % Robust local spacing based on nearest-neighbor distance inside stencil.
    % This avoids using the absolute minimum distance, which can be unstable
    % for random scattered points.

    n = size(Xloc,1);
    D = squareform_pdist(Xloc);

    D(1:n+1:end) = Inf;
    nnDist = min(D, [], 2);

    qEff = median(nnDist);

    if ~isfinite(qEff) || qEff <= 0
        qEff = min(nnDist(nnDist > 0));
    end

    if isempty(qEff) || ~isfinite(qEff) || qEff <= 0
        qEff = 1e-6;
    end
end

function [eta, ok] = nativeNormEta(Xloc, Yloc, m, epsShape, d)
    ok = true;

    y = Yloc(:);

    % Local amplitude normalization, consistent with norm-profile idea
    ynorm = sqrt(mean(y.^2));

    if ynorm < 1e-14
        eta = 1.0; % zero data are smooth for this diagnostic
        return;
    end

    y = y / ynorm;

    D = squareform_pdist(Xloc);
    K = maternKernel(D, m, epsShape, d);

    K = 0.5 * (K + K');

    n = size(K,1);
    nugget = 1e-12 * trace(K) / n;
    if nugget <= 0 || ~isfinite(nugget)
        nugget = 1e-12;
    end

    K = K + nugget * eye(n);

    % Cholesky solve for y' K^{-1} y
    [R, p] = chol(K);

    if p ~= 0
        K = K + 1e-9 * eye(n);
        [R, p] = chol(K);
    end

    if p ~= 0
        eta = NaN;
        ok = false;
        return;
    end

    alpha = R \ (R' \ y);
    val = y' * alpha;

    if val < 0 && abs(val) < 1e-10
        val = 0;
    end

    if val < 0 || ~isfinite(val)
        eta = NaN;
        ok = false;
        return;
    end

    eta = sqrt(val);
end

function K = maternKernel(D, m, epsShape, d)
    % Normalized Matern kernel:
    % K(r) = 2^(1-nu)/Gamma(nu) * (eps*r)^nu * K_nu(eps*r),
    % K(0) = 1.
    %
    % nu = m - d/2.
    %
    % This has Sobolev-scale Fourier decay comparable to
    % (eps^2 + |omega|^2)^(-m).

    nu = m - d/2;
    R = epsShape * D;

    K = zeros(size(R));
    zeroMask = R < 1e-14;
    nonzero = ~zeroMask;

    K(zeroMask) = 1.0;

    Rnz = R(nonzero);
    vals = (2^(1-nu) / gamma(nu)) .* (Rnz.^nu) .* besselk(nu, Rnz);

    bad = ~isfinite(vals);
    vals(bad) = 1.0;

    K(nonzero) = vals;
end

function D = squareform_pdist(X)
    % Pairwise Euclidean distance matrix without requiring pdist2.
    G = sum(X.^2,2);
    D2 = G + G' - 2*(X*X');
    D2(D2 < 0) = 0;
    D = sqrt(D2);
end