function cache = buildNativeNormCache(pointCoords, neighborCount, rbfScale, nuVec, useDistanceMatrixGrouping, distanceTolerance)
%BUILDNATIVENORMCACHE 预计算局部 native norm 所需的邻域和核矩阵分解。
%
% 输入：
%   pointCoords                 - 点云坐标，大小为 N x d，其中 d = 1, 2 或 3
%   neighborCount               - 每个点使用的近邻数量
%   rbfScale                    - Matérn 核函数的尺度参数
%   nuVec                       - Matérn 核函数参数列表
%   useDistanceMatrixGrouping   - 是否根据局部距离矩阵分组加速
%   distanceTolerance           - 距离矩阵分组容差，默认 0
%
% 输出：
%   cache                       - 缓存结构体
%
% 重要：
%   本函数会额外计算 shock detector 所需的 minSlope：
%       cache.detector.minSlope
%
%   minSlope 的计算方法：
%       选两个参考 stencil；
%       每个 stencil 上构造 +1/-1 jump；
%       计算对应 native norm profile slope；
%       取两个 slope 的中位数；
%       最后乘以 0.7。

if nargin < 6 || isempty(distanceTolerance)
    distanceTolerance = 0;
end
if nargin < 5 || isempty(useDistanceMatrixGrouping)
    useDistanceMatrixGrouping = false;
end
if nargin < 4 || isempty(nuVec)
    nuVec = [0.1, 3.0, 4.0];
end
if nargin < 3 || isempty(rbfScale)
    rbfScale = 1.0;
end
if nargin < 2 || isempty(neighborCount)
    neighborCount = 50;
end

if isvector(pointCoords)
    pointCoords = pointCoords(:);
end

if isempty(pointCoords)
    error('pointCoords 不能为空。');
end

if ~isnumeric(pointCoords)
    error('pointCoords 必须是数值矩阵。');
end

pointCoords = double(pointCoords);
[numPoints, spaceDim] = size(pointCoords);

if ~ismember(spaceDim, [1, 2, 3])
    error('目前只支持一维、二维和三维点云。');
end

if any(~isfinite(pointCoords(:)))
    error('pointCoords 中不能包含 NaN 或 Inf。');
end

if ~(isscalar(neighborCount) && isnumeric(neighborCount) && ...
        isfinite(neighborCount) && neighborCount == floor(neighborCount) && neighborCount >= 2)
    error('neighborCount 必须是至少为 2 的正整数。');
end

if neighborCount > numPoints
    error('neighborCount 不能大于点云中的总点数。');
end

if ~(isscalar(rbfScale) && isnumeric(rbfScale) && isfinite(rbfScale) && rbfScale > 0)
    error('rbfScale 必须是正数。');
end

if ~isnumeric(nuVec)
    error('nuVec 必须是数值向量。');
end

nuVec = double(nuVec(:).');

if isempty(nuVec) || any(~isfinite(nuVec)) || any(nuVec <= 0)
    error('nuVec 必须是非空正数向量。');
end

if ~isscalar(useDistanceMatrixGrouping) || ...
        ~(islogical(useDistanceMatrixGrouping) || isnumeric(useDistanceMatrixGrouping))
    error('useDistanceMatrixGrouping 必须是 true 或 false。');
end

if isnumeric(useDistanceMatrixGrouping) && ...
        (~isfinite(useDistanceMatrixGrouping) || ~ismember(useDistanceMatrixGrouping, [0, 1]))
    error('useDistanceMatrixGrouping 必须是 true 或 false。');
end

useDistanceMatrixGrouping = logical(useDistanceMatrixGrouping);

if ~(isscalar(distanceTolerance) && isnumeric(distanceTolerance) && ...
        isfinite(distanceTolerance) && distanceTolerance >= 0)
    error('distanceTolerance 必须是非负数。');
end

cache = struct();

cache.pointCoords = pointCoords;
cache.neighborCount = neighborCount;
cache.rbfScale = rbfScale;
cache.nuVec = nuVec;
cache.spaceDim = spaceDim;
cache.numPoints = numPoints;
cache.useDistanceMatrixGrouping = useDistanceMatrixGrouping;
cache.distanceTolerance = distanceTolerance;

% 每个点的 KNN 邻域。
cache.neighborIndices = knnsearch(pointCoords, pointCoords, 'K', neighborCount);

% 根据当前 neighborIndices 顺序下的完整距离矩阵分组。
if useDistanceMatrixGrouping
    [patternId, firstPatternIdx, numPatterns] = ...
        groupDistanceMatrixPatterns(pointCoords, cache.neighborIndices, distanceTolerance);
else
    patternId = (1:numPoints).';
    firstPatternIdx = (1:numPoints).';
    numPatterns = numPoints;
end

cache.patternId = patternId;
cache.numPatterns = numPatterns;
cache.factors = cell(numPatterns, numel(nuVec));

% 对每一个 pattern 构造局部 Matérn 核矩阵，并保存分解。
for pattern = 1:numPatterns
    representativePoint = firstPatternIdx(pattern);

    localIndices = cache.neighborIndices(representativePoint, :);
    localCoords = pointCoords(localIndices, :);

    localCoords = bsxfun(@minus, localCoords, pointCoords(representativePoint, :));

    distanceMatrix = DistanceMatrix(localCoords, localCoords);
    distanceMatrix = 0.5 * (distanceMatrix + distanceMatrix.');

    for nuId = 1:numel(nuVec)
        K = Matern_kernel(distanceMatrix, nuVec(nuId), spaceDim, rbfScale);
        K = 0.5 * (K + K.');

        cache.factors{pattern, nuId} = factorizeKernelMatrix(K);
    end
end

% 计算并缓存 shock detector 需要的 minSlope。
cache = addDetectorMinSlopeToCache(cache);

end


function [patternId, firstPatternIdx, numPatterns] = ...
    groupDistanceMatrixPatterns(pointCoords, neighborIndices, distanceTolerance)
%GROUPDISTANCEMATRIXPATTERNS 根据局部距离矩阵分组。
%
% 本函数不改变 neighborIndices 的顺序。
% 只有当前邻居顺序下的完整距离矩阵相同，才属于同一个 pattern。

[numPoints, ~] = size(pointCoords);
numNeighbors = size(neighborIndices, 2);

numDistanceEntries = numNeighbors * numNeighbors;

if distanceTolerance > 0
    patternRows = zeros(numPoints, numDistanceEntries, 'int64');
else
    patternRows = zeros(numPoints, numDistanceEntries);
end

for pointId = 1:numPoints
    localIndices = neighborIndices(pointId, :);
    localCoords = pointCoords(localIndices, :);

    localCoords = bsxfun(@minus, localCoords, pointCoords(pointId, :));

    distanceMatrix = DistanceMatrix(localCoords, localCoords);
    distanceMatrix = 0.5 * (distanceMatrix + distanceMatrix.');

    distanceVector = distanceMatrix(:).';

    if distanceTolerance > 0
        patternRows(pointId, :) = int64(round(distanceVector ./ distanceTolerance));
    else
        patternRows(pointId, :) = distanceVector;
    end
end

[~, firstPatternIdx, patternId] = unique(patternRows, 'rows');
numPatterns = numel(firstPatternIdx);

end


function factor = factorizeKernelMatrix(K)
%FACTORIZEKERNELMATRIX 对核矩阵进行分解。
%
% 优先使用 Cholesky。
% 如果 Cholesky 失败，则使用 QR。

factor = struct();
factor.method = 'chol';
factor.L = [];
factor.Q = [];
factor.R = [];

[L, cholFlag] = chol(K, 'lower');

if cholFlag == 0
    factor.L = L;
else
    [Q, R] = qr(K, 0);
    factor.method = 'qr';
    factor.Q = Q;
    factor.R = R;
end

end


function cache = addDetectorMinSlopeToCache(cache)
%ADDDETECTORMINSLOPETOCACHE 计算 shock detector 的 slope 阈值并存入 cache。
%
% 阈值计算：
%   选两个参考 stencil；
%   每个 stencil 构造 +1/-1 jump；
%   计算 native norm profile slope；
%   取中位数；
%   乘以 0.7。

detectorNuLow = 0.1;
detectorNuMid = 3.0;
detectorNuHigh = 4.0;

nuTolerance = 1e-14;
jumpSlopeFactor = 0.7;
numReferenceStencils = 5;
ratioFloor = eps;
negativeTolerance = 1e-10;

nuLowId = findNuId(cache.nuVec, detectorNuLow, nuTolerance);
nuMidId = findNuId(cache.nuVec, detectorNuMid, nuTolerance);
nuHighId = findNuId(cache.nuVec, detectorNuHigh, nuTolerance);

referencePointIds = chooseReferencePointIds(cache, numReferenceStencils);
referenceSlopes = NaN(numel(referencePointIds), 1);

for refId = 1:numel(referencePointIds)
    pointId = referencePointIds(refId);
    pattern = cache.patternId(pointId);

    referenceValues = buildReferenceJumpValues(cache, pointId);

    normLow = nativeNormFromFactor( ...
        referenceValues, cache.factors{pattern, nuLowId}, negativeTolerance);

    normMid = nativeNormFromFactor( ...
        referenceValues, cache.factors{pattern, nuMidId}, negativeTolerance);

    normHigh = nativeNormFromFactor( ...
        referenceValues, cache.factors{pattern, nuHighId}, negativeTolerance);

    referenceSlopes(refId) = computeProfileSlope( ...
        normLow, normMid, normHigh, ...
        detectorNuMid, detectorNuHigh, ratioFloor);
end

validSlopes = referenceSlopes(isfinite(referenceSlopes) & referenceSlopes > 0);

if isempty(validSlopes)
    error('无法自动计算 detector minSlope：两个参考 stencil 的 jump slope 都无效。');
end

referenceSlope = median(validSlopes);
minSlope = jumpSlopeFactor * referenceSlope;

cache.detector = struct();
cache.detector.nuLow = detectorNuLow;
cache.detector.nuMid = detectorNuMid;
cache.detector.nuHigh = detectorNuHigh;

cache.detector.nuLowId = nuLowId;
cache.detector.nuMidId = nuMidId;
cache.detector.nuHighId = nuHighId;

cache.detector.jumpSlopeFactor = jumpSlopeFactor;
cache.detector.numReferenceStencils = numel(referencePointIds);
cache.detector.referencePointIds = referencePointIds(:);
cache.detector.referencePatternIds = cache.patternId(referencePointIds(:));
cache.detector.referenceSlopes = referenceSlopes(:);
cache.detector.referenceSlope = referenceSlope;
cache.detector.minSlope = minSlope;

% 额外保留一个直接字段，方便查看。
cache.detectorMinSlope = minSlope;

end


function idx = findNuId(nuVec, targetNu, tolerance)
%FINDNUID 在 nuVec 中找到指定 nu 的位置。

idx = find(abs(nuVec - targetNu) <= tolerance * max(1, abs(targetNu)), 1);

if isempty(idx)
    error(['nuVec 中找不到 detector 需要的 nu = %.16g。', ...
           '请确保 nuVec 包含 [0.1, 3.0, 4.0]。'], targetNu);
end

end


function referencePointIds = chooseReferencePointIds(cache, numReferenceStencils)
%CHOOSEREFERENCEPOINTIDS 选择用于标定 jump slope 的参考点。
%
% 选择原则：
%   1. 优先选择离点云中心最近的点；
%   2. 尽量选择不同 pattern 的 stencil；
%   3. 如果不同 pattern 不够，再补充其他最近点。

pointCoords = cache.pointCoords;
centerCoord = mean(pointCoords, 1);

diffCoord = bsxfun(@minus, pointCoords, centerCoord);
distanceToCenter = sum(diffCoord.^2, 2);

[~, order] = sort(distanceToCenter, 'ascend');

referencePointIds = [];
usedPatterns = [];

for k = 1:numel(order)
    pointId = order(k);
    pattern = cache.patternId(pointId);

    if isempty(usedPatterns) || ~ismember(pattern, usedPatterns)
        referencePointIds(end + 1, 1) = pointId; %#ok<AGROW>
        usedPatterns(end + 1, 1) = pattern; %#ok<AGROW>
    end

    if numel(referencePointIds) >= numReferenceStencils
        return;
    end
end

% 如果不同 pattern 不够，则补充最近的其他点。
for k = 1:numel(order)
    pointId = order(k);

    if ~ismember(pointId, referencePointIds)
        referencePointIds(end + 1, 1) = pointId; %#ok<AGROW>
    end

    if numel(referencePointIds) >= numReferenceStencils
        return;
    end
end

end


function referenceValues = buildReferenceJumpValues(cache, pointId)
%BUILDREFERENCEJUMPVALUES 在指定 stencil 上构造 +1/-1 jump。
%
% 做法：
%   根据局部坐标的第一主方向排序；
%   前 floor(K/2) 个点设为 +1；
%   剩余点设为 -1。

neighborCount = cache.neighborCount;

localIndices = cache.neighborIndices(pointId, :);
localCoords = cache.pointCoords(localIndices, :);
localCoords = bsxfun(@minus, localCoords, cache.pointCoords(pointId, :));

centeredCoords = bsxfun(@minus, localCoords, mean(localCoords, 1));

if norm(centeredCoords, 'fro') == 0
    projection = (1:neighborCount).';
else
    [~, ~, V] = svd(centeredCoords, 'econ');
    direction = V(:, 1);
    projection = centeredCoords * direction;
end

[~, order] = sort(projection, 'ascend');

numPlus = floor(neighborCount / 2);

referenceValues = -ones(neighborCount, 1);
referenceValues(order(1:numPlus)) = 1;

end


function normValue = nativeNormFromFactor(f, factor, negativeTolerance)
%NATIVENORMFROMFACTOR 使用缓存分解计算 sqrt(f' K^{-1} f)。

f = double(f(:));

switch factor.method
    case 'chol'
        v = factor.L \ f;
        norm2 = v.' * v;

    case 'qr'
        y = factor.Q.' * f;
        alpha = factor.R \ y;
        norm2 = f.' * alpha;

    otherwise
        error('未知的缓存分解方法：%s。', factor.method);
end

if ~isreal(norm2) || ~isfinite(norm2)
    error('native norm 计算失败：结果不是有限实数。');
end

if norm2 < 0
    if norm2 > -negativeTolerance
        norm2 = 0;
    else
        error('native norm 平方为负数：%.3e。', norm2);
    end
end

normValue = sqrt(norm2);

end


function slope = computeProfileSlope(normLow, normMid, normHigh, nuMid, nuHigh, ratioFloor)
%COMPUTEPROFILESLOPE 计算 native norm profile 在 mid/high 之间的斜率。

baseNorm = max(normLow, ratioFloor);

ratioMidToLow = normMid / baseNorm;
ratioHighToLow = normHigh / baseNorm;

logMid = log(max(ratioMidToLow, realmin));
logHigh = log(max(ratioHighToLow, realmin));

slope = (logHigh - logMid) / (nuHigh - nuMid);

end