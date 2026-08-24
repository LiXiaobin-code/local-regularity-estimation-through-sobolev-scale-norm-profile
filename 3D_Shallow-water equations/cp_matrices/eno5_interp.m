function w = eno5_interp(cp, f, x, onlyMakeCache)
%ENO5_INTERP degree-5 ENO interpolation in 2D/3D (tensor-product)
% w = eno5_interp(cpgrid, f, [cpx cpy (cpz)])
% Similar interface and cache pattern to your weno6_interp, but the
% 1D building block is pure ENO of degree 5 (6 points).
%
% ENO5 in 1D:
% - local stencil is [i-2, i-1, i, i+1, i+2, i+3], with base i=3
% - hard ENO selection of a 6-point stencil using divided differences
% - evaluate the unique degree-5 polynomial via Newton form.
%
% Dimensions determined from size(x,2). Requires cp.x1d,.y1d, (and .z1d),
% and cp.band. Assumes uniform local spacing.

if (nargin < 4)
    onlyMakeCache = false;
else
    if (ischar(onlyMakeCache) && strcmpi(onlyMakeCache,'cache'))
        onlyMakeCache = true;
    end
end

if (nargin == 2)
    % have previous cached computations, stored in "cp"
    dim = cp.dim;
    if (dim == 2)
        w = eno5_interp2d(cp, f);
    else
        w = eno5_interp3d(cp, f);
    end
    return
end

[~,dim] = size(x);
if dim == 2
    Cache = eno5_interp2d_makecache(cp, f, x);
elseif dim == 3
    Cache = eno5_interp3d_makecache(cp, f, x);
else
    error('ENO5 only implemented for 2D/3D');
end

if ~onlyMakeCache
    if dim == 2
        w = eno5_interp2d(Cache, f);
    else
        w = eno5_interp3d(Cache, f);
    end
else
    w = Cache;
end
end

function w = eno5_interp2d(Cache, f)
%ENO5_INTERP2D tensor-product ENO5 in 2D
C = Cache.C;
xi = Cache.xi;
yi = Cache.yi;
x = Cache.x;
y = Cache.y;
dx = Cache.dx;
dy = Cache.dy;

u = cell(1,6);
for j = 1:6
    % six shifted columns along x for fixed y-shift j
    u{j} = helper1d_eno5( ...
        {C{1,j}*f, C{2,j}*f, C{3,j}*f, C{4,j}*f, C{5,j}*f, C{6,j}*f}, ...
        xi, dx, x);
end
w = helper1d_eno5({u{1}, u{2}, u{3}, u{4}, u{5}, u{6}}, yi, dy, y);
end

function w = eno5_interp3d(Cache, f)
%ENO5_INTERP3D tensor-product ENO5 in 3D
C = Cache.C;
xi = Cache.xi;
yi = Cache.yi;
zi = Cache.zi;
x = Cache.x;
y = Cache.y;
z = Cache.z;
dx = Cache.dx;
dy = Cache.dy;
dz = Cache.dz;

u = cell(1,6);
v = cell(1,6);
for k = 1:6
    for j = 1:6
        u{j} = helper1d_eno5( ...
            {C{1,j,k}*f, C{2,j,k}*f, C{3,j,k}*f, C{4,j,k}*f, C{5,j,k}*f, C{6,j,k}*f}, ...
            xi, dx, x);
    end
    v{k} = helper1d_eno5({u{1}, u{2}, u{3}, u{4}, u{5}, u{6}}, yi, dy, y);
end
w = helper1d_eno5({v{1}, v{2}, v{3}, v{4}, v{5}, v{6}}, zi, dz, z);
end

function u = helper1d_eno5(F, xi, dx, y)
%HELPER1D_ENO5
% Interpolate using degree-5 ENO on 6 points.
% Inputs:
% F - cell array {f_{i-2}, f_{i-1}, f_{i}, f_{i+1}, f_{i+2}, f_{i+3}}
% each entry is a column vector for all query points
% xi - base physical position corresponding to index i (so usable window
% is [i-2, ..., i+3] and y is between x(i) and x(i+1))
% dx - uniform spacing
% y - query locations (vector same size as xi)
%
% For each query row r, we:
% - Build local values on indices j=-2..+3
% - Compute forward divided differences at base i (index 0) and neighbors
% - ENO select a 6-point stencil by minimizing magnitude of next-order diff
% - Evaluate the unique degree-5 Newton polynomial at y(r)
%
% Vectorized over rows.

% Arrange data vectors
f_m2 = F{1}; f_m1 = F{2}; f_0 = F{3}; f_p1 = F{4}; f_p2 = F{5}; f_p3 = F{6};

% Local coordinates t = (y - xi)/dx
t = (y - xi) ./ dx;

% We will perform ENO selection per row, then evaluate polynomial.
n = numel(t);
u = zeros(n,1);

% Pre-assemble point values in order j = -2:-1:3
% v(:,k) corresponds to index j = k-3, i.e., k=1->-2, 2->-1, 3->0, 4->1, 5->2, 6->3
v = [f_m2, f_m1, f_0, f_p1, f_p2, f_p3];

% For uniform grids, the divided difference denominators are powers of dx,
% but ENO selection uses magnitudes only; dx factors are common and can be
% ignored for the selection step. For the final evaluation, we use Newton
% form with unit-spaced nodes in t, i.e., nodes at -2,-1,0,1,2,3.

% We’ll compute divided differences table per row on-the-fly in small size (6x6).
% To keep memory reasonable yet vectorized, do it in chunks if needed.
chunk = 4096;
for s = 1:chunk:n
    e = min(n, s+chunk-1);
    m = e - s + 1;
    vv = v(s:e, :);      % m x 6
    tt = t(s:e);         % m x 1

    % Nodes in local index space (unit steps): X = [-2 -1 0 1 2 3]
    X = [-2 -1 0 1 2 3];

    % Build full divided difference table per row (size 6x6)
    % dd(:,1) = f at nodes; dd(:,k) is k-th order forward divided diffs (length 6-k+1)
    dd = zeros(m, 6, 6);
    dd(:, :, 1) = vv; % order 0, point values

    for k = 2:6
        for j = 1:(7-k) % number of entries at this order
            denom = X(j+k-1) - X(j);
            % denom are integers; never zero for distinct nodes
            dd(:, j, k) = (dd(:, j+1, k-1) - dd(:, j, k-1)) ./ denom;
        end
    end

    % ENO selection:
    % Start with the closest base node j=3 (X=0) and neighbor j=4 (X=1)
    % Then at each order choose to extend left or right based on which next
    % divided difference magnitude is smaller at the boundary we would add.
    %
    % Track current stencil bounds [L,R] in indices 1..6 (X = -2..3).
    L = 3; R = 4;    % start with {0,1}
    % For degree-5 polynomial we need 6 nodes total; already have 2 -> add 4 more
    for k = 3:6
        % Candidates to extend:
        canLeft  = (L > 1);
        canRight = (R < 6);

        if canLeft && canRight
            % Compare magnitudes of next-order divided differences at the two possible new edges.
            % Heuristic: compare the boundary dd corresponding to including the leftmost vs rightmost new node.
            % At order q = current number of nodes - 1, the new divided difference we consider
            % corresponds to the outermost interval.
            q = (R - L); % current degree
            % Left extension would create new block [L-1, R] with outer dd at position L-1 of order q+1
            dL = abs(dd(:, L-1, q+1+1)); % dd order index is k = q+2 (since dd(:,:,1) is order 0)
            % Right extension would create [L, R+1] with outer dd at position L of order q+1
            dR = abs(dd(:, L,   q+1+1));
            % Choose the side with smaller average magnitude (or max)
            if mean(dL) <= mean(dR)
                L = L - 1;
            else
                R = R + 1;
            end
        elseif canLeft
            L = L - 1;
        elseif canRight
            R = R + 1;
        end
    end

    % Now evaluate the Newton polynomial on the chosen [L,R] stencils.
    % Extract the Newton coefficients for each row based on forward differences at L.
    % Convert dd at base index L into Newton coefficients a0..a5:
    % a0 = f[x_L]
    % a1 = f[x_L,x_{L+1}]
    % ...
    % a5 = f[x_L,...,x_R]
    % Extract Newton coefficients at the selected start index L (scalar)
    a = zeros(m, 6);
    for ord = 1:6
        a(:, ord) = dd(:, L, ord); % same column L for all rows
    end

    % Evaluate Newton form at t using nodes X(L:L+k-1):
    % P(t) = a0
    %      + a1*(t - X_L)
    %      + a2*(t - X_L)*(t - X_{L+1})
    %      + ...
    ttloc = tt;
    % Evaluate Newton form at t using scalar L
    val = a(:,1);
    prod = ones(m,1);
    for k = 2:6
        prod = prod .* (ttloc - X(L + (k-2)));
        val = val + a(:,k) .* prod;
    end

    % Since we used unit-spaced nodes in t, no extra dx scalings are needed
    % beyond the mapping t=(y-xi)/dx.
    u(s:e) = val;
end
end

function Cache = eno5_interp2d_makecache(cp, f, xy)
% Cache same as weno6 but we still use 6-point shifts in each direction.
x1d = cp.x1d; y1d = cp.y1d;
Nx = length(x1d); Ny = length(y1d);
dx = x1d(2)-x1d(1); dy = y1d(2)-y1d(1);

relpt = [x1d(1) y1d(1)];
[ijk, X] = findGridInterpBasePt_vec(xy, 5, relpt, [dx dy]); % base between i and i+1
xi = X(:,1) + 2*dx;
yi = X(:,2) + 2*dy;
ijk = ijk + 2;

I = sub2ind([Ny Nx], ijk(:,2), ijk(:,1));
B = findInBand(I, cp.band, Nx*Ny);

[E, W, N, S] = neighbourMatrices(cp, cp.band, cp.band);

C = cell(6,6);
Isp = speye(size(W));
T1 = {W*W, W, Isp, E, E*E, E*E*E};
T2 = {S*S, S, Isp, N, N*N, N*N*N};
for i=1:6
    for j=1:6
        C{i,j} = B * T1{i} * T2{j};
    end
end

Cache.C = C;
Cache.xi = xi; Cache.yi = yi;
Cache.x = xy(:,1); Cache.y = xy(:,2);
Cache.dx = dx; Cache.dy = dy;
Cache.dim = 2;
end

function Cache = eno5_interp3d_makecache(cp, f, xyz)
x1d = cp.x1d; y1d = cp.y1d; z1d = cp.z1d;
Nx = length(x1d); Ny = length(y1d); Nz = length(z1d);
dx = x1d(2)-x1d(1); dy = y1d(2)-y1d(1); dz = z1d(2)-z1d(1);

relpt = [x1d(1) y1d(1) z1d(1)];
[ijk, X] = findGridInterpBasePt_vec(xyz, 5, relpt, [dx dy dz]);
xi = X(:,1) + 2*dx;
yi = X(:,2) + 2*dy;
zi = X(:,3) + 2*dz;
ijk = ijk + 2;

I = sub2ind([Ny Nx Nz], ijk(:,2), ijk(:,1), ijk(:,3));
B = findInBand(I, cp.band, Nx*Ny*Nz);

[E, W, N, S, U, D] = neighbourMatrices(cp, cp.band, cp.band);

C = cell(6,6,6);
Isp = speye(size(W));
T1 = {W*W, W, Isp, E, E*E, E*E*E};
T2 = {S*S, S, Isp, N, N*N, N*N*N};
T3 = {D*D, D, Isp, U, U*U, U*U*U};
for i=1:6
    for j=1:6
        for k=1:6
            C{i,j,k} = B * T1{i} * T2{j} * T3{k};
        end
    end
end

Cache.C = C;
Cache.xi = xi; Cache.yi = yi; Cache.zi = zi;
Cache.x = xyz(:,1); Cache.y = xyz(:,2); Cache.z = xyz(:,3);
Cache.dx = dx; Cache.dy = dy; Cache.dz = dz;
Cache.dim = 3;
end