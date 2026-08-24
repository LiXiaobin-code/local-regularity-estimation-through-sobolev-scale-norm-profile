function shockIndices = detectShockIndicesCached_fast(values, cache, opts)
%DETECTSHOCKINDICESCACHED_FAST Fast version of detectShockIndicesCached.
%
% The detector logic is kept consistent with detectShockIndicesCached:
%   high-nu native norm -> IQR candidates -> low/mid/high profile slope
%   -> x-intercept.
%
% If all cache factors are Cholesky factors and native_norm_chol_batch_mex is
% available, native norms are computed by C++ MEX. Otherwise this falls back
% to a grouped MATLAB implementation.

if nargin < 3 || isempty(opts)
    opts = struct();
end

opts = fillDetectorOptionsFast(opts);
validateNativeNormCacheFast(cache);

if ~isnumeric(values) || ~isvector(values)
    error('values must be a numeric vector.');
end
if ~isreal(values)
    error('values must be real.');
end

values = double(values(:));
numPoints = numel(values);
if numPoints ~= cache.numPoints
    error('values length must equal cache.numPoints.');
end
if any(~isfinite(values))
    error('values cannot contain NaN or Inf.');
end

shockIndices = [];

valueScale = max(1, max(abs(values)));
valueVariation = max(abs(values - values(1)));
if valueVariation <= opts.constantTolerance * valueScale
    return;
end

nuLowId = cache.detector.nuLowId;
nuMidId = cache.detector.nuMidId;
nuHighId = cache.detector.nuHighId;
nuMid = cache.detector.nuMid;
nuHigh = cache.detector.nuHigh;
minSlope = cache.detector.minSlope;

[useCholMex, patternGroups] = chooseBackend(cache);

if useCholMex
    highOrderNorm = native_norm_chol_batch_mex(values, ...
        cache.neighborIndices, cache.patternId, cache.factors, nuHighId);
else
    highOrderNorm = computeGroupedNorm(values, cache, patternGroups, nuHighId, opts.BatchColumns);
end

isValid = isfinite(highOrderNorm);
if nnz(isValid) < 3
    return;
end

upperThreshold = computeIqrUpperThresholdFast( ...
    highOrderNorm(isValid), opts.iqrFactor, opts.spreadTolerance);
if ~isfinite(upperThreshold)
    return;
end

normFloor = opts.normFloorFactor * max(highOrderNorm(isValid));
candidateIndices = find( ...
    isValid & ...
    highOrderNorm > upperThreshold & ...
    highOrderNorm >= normFloor);

if isempty(candidateIndices)
    return;
end

if useCholMex
    normLow = native_norm_chol_batch_mex(values, ...
        cache.neighborIndices, cache.patternId, cache.factors, nuLowId, candidateIndices);
    normMid = native_norm_chol_batch_mex(values, ...
        cache.neighborIndices, cache.patternId, cache.factors, nuMidId, candidateIndices);
else
    normLow = computeCandidateNorm(values, cache, patternGroups, candidateIndices, nuLowId, opts.BatchColumns);
    normMid = computeCandidateNorm(values, cache, patternGroups, candidateIndices, nuMidId, opts.BatchColumns);
end
normHigh = highOrderNorm(candidateIndices);

baseNorm = max(normLow, opts.ratioFloor);
ratioMidToLow = normMid ./ baseNorm;
ratioHighToLow = normHigh ./ baseNorm;

logMid = log(max(ratioMidToLow, realmin));
logHigh = log(max(ratioHighToLow, realmin));

slope = (logHigh - logMid) ./ (nuHigh - nuMid);
intercept = logMid - slope .* nuMid;

xIntercept = Inf(numel(candidateIndices), 1);
validSlope = isfinite(slope) & slope > minSlope;
xIntercept(validSlope) = -intercept(validSlope) ./ slope(validSlope);

shockMask = ...
    validSlope & ...
    isfinite(xIntercept) & ...
    xIntercept < opts.interceptCutoff;

shockIndices = candidateIndices(shockMask);
end

function [useCholMex, patternGroups] = chooseBackend(cache)
useCholMex = false;
patternGroups = [];

if exist('native_norm_chol_batch_mex', 'file') == 3
    if isfield(cache, 'allCholFactors')
        useCholMex = logical(cache.allCholFactors);
    else
        useCholMex = allFactorsAreChol(cache);
    end
end

if ~useCholMex
    if isfield(cache, 'patternGroups') && numel(cache.patternGroups) == cache.numPatterns
        patternGroups = cache.patternGroups;
    else
        patternGroups = cell(cache.numPatterns, 1);
        for patternId = 1:cache.numPatterns
            patternGroups{patternId} = find(cache.patternId == patternId);
        end
    end
end
end

function tf = allFactorsAreChol(cache)
tf = iscell(cache.factors) && ~isempty(cache.factors);
if ~tf
    return;
end
for patternId = 1:size(cache.factors, 1)
    for nuId = 1:size(cache.factors, 2)
        factor = cache.factors{patternId, nuId};
        if ~isstruct(factor) || ~isfield(factor, 'method') || ~strcmp(factor.method, 'chol')
            tf = false;
            return;
        end
    end
end
end

function norms = computeGroupedNorm(values, cache, patternGroups, nuId, batchColumns)
norms = NaN(cache.numPoints, 1);
for patternId = 1:cache.numPatterns
    pointIds = patternGroups{patternId};
    if isempty(pointIds)
        continue;
    end
    norms(pointIds) = computePatternNorms(values, cache, patternId, nuId, pointIds, batchColumns);
end
end

function norms = computeCandidateNorm(values, cache, patternGroups, candidateIndices, nuId, batchColumns)
norms = NaN(numel(candidateIndices), 1);
candidatePosition = zeros(cache.numPoints, 1);
candidatePosition(candidateIndices) = 1:numel(candidateIndices);
isCandidate = false(cache.numPoints, 1);
isCandidate(candidateIndices) = true;

for patternId = 1:cache.numPatterns
    groupPointIds = patternGroups{patternId};
    pointIds = groupPointIds(isCandidate(groupPointIds));
    if isempty(pointIds)
        continue;
    end
    pos = candidatePosition(pointIds);
    norms(pos) = computePatternNorms(values, cache, patternId, nuId, pointIds, batchColumns);
end
end

function norms = computePatternNorms(values, cache, patternId, nuId, pointIds, batchColumns)
numLocal = numel(pointIds);
norms = NaN(numLocal, 1);
factor = cache.factors{patternId, nuId};

for startCol = 1:batchColumns:numLocal
    endCol = min(numLocal, startCol + batchColumns - 1);
    cols = startCol:endCol;
    neighborBlock = cache.neighborIndices(pointIds(cols), :);
    localValues = reshape(values(neighborBlock), numel(cols), cache.neighborCount).';
    norms(cols) = cachedNativeNormBatch(localValues, factor, optsNegativeTolerance()).';
end
end

function normValues = cachedNativeNormBatch(F, factor, negativeTolerance)
F = double(F);
if isempty(F)
    normValues = zeros(1, 0);
    return;
end

switch factor.method
    case 'chol'
        V = factor.L \ F;
        norm2 = sum(V .* V, 1);
    case 'qr'
        alpha = factor.R \ (factor.Q.' * F);
        norm2 = sum(F .* alpha, 1);
    otherwise
        error('Unknown cached native norm factorization method: %s.', factor.method);
end

if any(~isreal(norm2)) || any(~isfinite(norm2))
    error('native norm failed: result is complex or not finite. Please adjust rbfScale or nuVec.');
end
if any(norm2 < -negativeTolerance)
    error('native norm squared is negative. Please adjust rbfScale or nuVec.');
end

normValues = sqrt(max(norm2, 0));
end

function tol = optsNegativeTolerance()
tol = 1e-10;
end

function upperThreshold = computeIqrUpperThresholdFast(data, iqrFactor, spreadTolerance)
data = data(:);
data = data(isfinite(data));
if isempty(data)
    upperThreshold = Inf;
    return;
end

dataScale = max(1, max(abs(data)));
q1 = prctile(data, 25);
q3 = prctile(data, 75);
iqrWidth = q3 - q1;

if iqrWidth > spreadTolerance * dataScale
    upperThreshold = q3 + iqrFactor * iqrWidth;
    return;
end

stdValue = std(data);
if stdValue > spreadTolerance * dataScale
    upperThreshold = mean(data) + 3 * stdValue;
else
    upperThreshold = Inf;
end
end

function opts = fillDetectorOptionsFast(opts)
if isfield(opts, 'minSlope')
    error('opts.minSlope is disabled. Use buildNativeNormCache to create cache.detector.minSlope.');
end

opts.iqrFactor = getOptionFast(opts, 'iqrFactor', 1.5);
opts.normFloorFactor = getOptionFast(opts, 'normFloorFactor', 1e-2);
opts.interceptCutoff = getOptionFast(opts, 'interceptCutoff', 0.5);
opts.constantTolerance = getOptionFast(opts, 'constantTolerance', 1e-14);
opts.spreadTolerance = getOptionFast(opts, 'spreadTolerance', 1e-14);
opts.ratioFloor = getOptionFast(opts, 'ratioFloor', eps);
opts.BatchColumns = getOptionFast(opts, 'BatchColumns', 4096);

if opts.iqrFactor < 0 || opts.normFloorFactor < 0 || opts.constantTolerance < 0 || ...
        opts.spreadTolerance < 0 || opts.BatchColumns < 1
    error('Detector options contain invalid negative values.');
end
if opts.interceptCutoff <= 0 || opts.ratioFloor <= 0
    error('interceptCutoff and ratioFloor must be positive.');
end
end

function value = getOptionFast(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end

function validateNativeNormCacheFast(cache)
requiredFields = { ...
    'pointCoords', ...
    'neighborIndices', ...
    'patternId', ...
    'factors', ...
    'neighborCount', ...
    'rbfScale', ...
    'nuVec', ...
    'spaceDim', ...
    'numPoints', ...
    'numPatterns', ...
    'detector'};

for k = 1:numel(requiredFields)
    fieldName = requiredFields{k};
    if ~isfield(cache, fieldName)
        error('cache is missing field: %s.', fieldName);
    end
end

if size(cache.pointCoords, 1) ~= cache.numPoints || ...
        size(cache.neighborIndices, 1) ~= cache.numPoints || ...
        size(cache.neighborIndices, 2) ~= cache.neighborCount || ...
        numel(cache.patternId) ~= cache.numPoints
    error('cache dimensions are inconsistent.');
end

detectorFields = {'nuLowId', 'nuMidId', 'nuHighId', 'nuMid', 'nuHigh', 'minSlope'};
for k = 1:numel(detectorFields)
    fieldName = detectorFields{k};
    if ~isfield(cache.detector, fieldName)
        error('cache.detector is missing field: %s.', fieldName);
    end
end
end
