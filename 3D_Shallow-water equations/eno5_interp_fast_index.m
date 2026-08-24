function w = eno5_interp_fast_index(cp, f, x, onlyMakeCache)
%ENO5_INTERP_FAST_INDEX Candidate ENO5 acceleration using index caches.
%
% This version replaces sparse selection matrix products C{i,j,k}*f with
% direct indexing f(idx{i,j,k}). It is numerically identical when every row
% of each C matrix has exactly one unit entry.

if nargin < 4
    onlyMakeCache = false;
else
    if ischar(onlyMakeCache) && strcmpi(onlyMakeCache, 'cache')
        onlyMakeCache = true;
    end
end

if nargin == 2
    if isfield(cp, 'idx')
        Cache = cp;
    else
        Cache = addIndexCache(cp);
    end
    if Cache.dim == 2
        w = eno5_interp2d_index(Cache, f);
    else
        w = eno5_interp3d_index(Cache, f);
    end
    return;
end

Cache = eno5_interp(cp, f, x, true);
Cache = addIndexCache(Cache);
if onlyMakeCache
    w = Cache;
    return;
end

if Cache.dim == 2
    w = eno5_interp2d_index(Cache, f);
else
    w = eno5_interp3d_index(Cache, f);
end
end

function Cache = addIndexCache(Cache)
if isfield(Cache, 'idx')
    return;
end

C = Cache.C;
idx = cell(size(C));
for q = 1:numel(C)
    A = C{q};
    [row, col, val] = find(A);
    [row, order] = sort(row);
    col = col(order);
    val = val(order);
    if numel(row) ~= size(A, 1) || ~isequal(row, (1:size(A, 1)).') || any(val ~= 1)
        error('ENO5 index cache requires every C row to contain exactly one unit entry.');
    end
    idx{q} = uint32(col);
end
Cache.idx = idx;
end

function w = eno5_interp2d_index(Cache, f)
idx = Cache.idx;
xi = Cache.xi;
yi = Cache.yi;
x = Cache.x;
y = Cache.y;
dx = Cache.dx;
dy = Cache.dy;

u = cell(1, 6);
for j = 1:6
    u{j} = helper1d_eno5_fast_index( ...
        f(idx{1,j}), f(idx{2,j}), f(idx{3,j}), ...
        f(idx{4,j}), f(idx{5,j}), f(idx{6,j}), ...
        xi, dx, x);
end
w = helper1d_eno5_fast_index(u{1}, u{2}, u{3}, u{4}, u{5}, u{6}, yi, dy, y);
end

function w = eno5_interp3d_index(Cache, f)
idx = Cache.idx;
xi = Cache.xi;
yi = Cache.yi;
zi = Cache.zi;
x = Cache.x;
y = Cache.y;
z = Cache.z;
dx = Cache.dx;
dy = Cache.dy;
dz = Cache.dz;

u = cell(1, 6);
v = cell(1, 6);
for k = 1:6
    for j = 1:6
        u{j} = helper1d_eno5_fast_index( ...
            f(idx{1,j,k}), f(idx{2,j,k}), f(idx{3,j,k}), ...
            f(idx{4,j,k}), f(idx{5,j,k}), f(idx{6,j,k}), ...
            xi, dx, x);
    end
    v{k} = helper1d_eno5_fast_index(u{1}, u{2}, u{3}, u{4}, u{5}, u{6}, yi, dy, y);
end
w = helper1d_eno5_fast_index(v{1}, v{2}, v{3}, v{4}, v{5}, v{6}, zi, dz, z);
end

function u = helper1d_eno5_fast_index(f_m2, f_m1, f_0, f_p1, f_p2, f_p3, xi, dx, y)
persistent useMex hasMex
if isempty(useMex)
    useMex = ~strcmp(getenv('ENO5_INTERP_FAST_DISABLE_MEX'), '1');
    hasMex = exist('helper1d_eno5_mex', 'file') == 3;
end

if useMex && hasMex
    u = helper1d_eno5_mex(f_m2, f_m1, f_0, f_p1, f_p2, f_p3, xi, dx, y);
    return;
end

t = (y - xi) ./ dx;

v1 = f_m2(:); v2 = f_m1(:); v3 = f_0(:);
v4 = f_p1(:); v5 = f_p2(:); v6 = f_p3(:);

d12 = v2 - v1;
d22 = v3 - v2;
d32 = v4 - v3;
d42 = v5 - v4;
d52 = v6 - v5;

d13 = (d22 - d12) / 2;
d23 = (d32 - d22) / 2;
d33 = (d42 - d32) / 2;
d43 = (d52 - d42) / 2;

d14 = (d23 - d13) / 3;
d24 = (d33 - d23) / 3;
d34 = (d43 - d33) / 3;

d15 = (d24 - d14) / 4;
d25 = (d34 - d24) / 4;
d16 = (d25 - d15) / 5;

prodTerm = t + 2;
u = v1 + d12 .* prodTerm;
prodTerm = prodTerm .* (t + 1);
u = u + d13 .* prodTerm;
prodTerm = prodTerm .* t;
u = u + d14 .* prodTerm;
prodTerm = prodTerm .* (t - 1);
u = u + d15 .* prodTerm;
prodTerm = prodTerm .* (t - 2);
u = u + d16 .* prodTerm;
end
