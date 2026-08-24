function cache = buildNativeNormCache_fast(pointCoords, neighborCount, rbfScale, nuVec, ...
    useDistanceMatrixGrouping, distanceTolerance, cacheFile)
%BUILDNATIVENORMCACHE_FAST Cached wrapper around buildNativeNormCache.
%
% This function keeps the original A01 cache construction and detector
% minSlope logic unchanged. It only adds:
%   1. optional on-disk cache loading/saving;
%   2. patternGroups for faster grouped MATLAB fallback;
%   3. allCholFactors flag for native_norm_chol_batch_mex.

if nargin < 7
    cacheFile = '';
end
if nargin < 6
    distanceTolerance = [];
end
if nargin < 5
    useDistanceMatrixGrouping = [];
end
if nargin < 4
    nuVec = [];
end
if nargin < 3
    rbfScale = [];
end
if nargin < 2
    neighborCount = [];
end

signature = makeCacheSignature(pointCoords, neighborCount, rbfScale, nuVec, ...
    useDistanceMatrixGrouping, distanceTolerance);

if ~isempty(cacheFile) && isfile(cacheFile)
    S = load(cacheFile, 'cache', 'signature');
    if isfield(S, 'signature') && isequal(S.signature, signature)
        cache = addFastFields(S.cache);
        if ~isfield(S.cache, 'patternGroups') || ~isfield(S.cache, 'allCholFactors')
            save(cacheFile, 'cache', 'signature', '-v7.3');
        end
        return;
    end
end

cache = buildNativeNormCache(pointCoords, neighborCount, rbfScale, nuVec, ...
    useDistanceMatrixGrouping, distanceTolerance);
cache = addFastFields(cache);

if ~isempty(cacheFile)
    cacheDir = fileparts(cacheFile);
    if ~isempty(cacheDir) && ~isfolder(cacheDir)
        mkdir(cacheDir);
    end
    save(cacheFile, 'cache', 'signature', '-v7.3');
end
end

function cache = addFastFields(cache)
cache = addPatternGroups(cache);
cache = addCholFactorFlag(cache);
end

function cache = addPatternGroups(cache)
if isfield(cache, 'patternGroups') && numel(cache.patternGroups) == cache.numPatterns
    return;
end

patternGroups = cell(cache.numPatterns, 1);
for patternId = 1:cache.numPatterns
    patternGroups{patternId} = find(cache.patternId == patternId);
end
cache.patternGroups = patternGroups;
end

function cache = addCholFactorFlag(cache)
if isfield(cache, 'allCholFactors') && islogical(cache.allCholFactors) && isscalar(cache.allCholFactors)
    return;
end

allCholFactors = iscell(cache.factors) && ~isempty(cache.factors);
if allCholFactors
    for patternId = 1:size(cache.factors, 1)
        for nuId = 1:size(cache.factors, 2)
            factor = cache.factors{patternId, nuId};
            if ~isstruct(factor) || ~isfield(factor, 'method') || ~strcmp(factor.method, 'chol')
                allCholFactors = false;
                break;
            end
        end
        if ~allCholFactors
            break;
        end
    end
end
cache.allCholFactors = allCholFactors;
end

function signature = makeCacheSignature(pointCoords, neighborCount, rbfScale, nuVec, ...
    useDistanceMatrixGrouping, distanceTolerance)
if isvector(pointCoords)
    pointCoords = pointCoords(:);
end
pointCoords = double(pointCoords);

signature = struct();
signature.numPoints = size(pointCoords, 1);
signature.spaceDim = size(pointCoords, 2);
signature.neighborCount = neighborCount;
signature.rbfScale = rbfScale;
signature.nuVec = double(nuVec(:).');
signature.useDistanceMatrixGrouping = logical(useDistanceMatrixGrouping);
signature.distanceTolerance = distanceTolerance;
signature.coordSize = size(pointCoords);
signature.coordSum = sum(pointCoords, 1);
signature.coordSumSq = sum(pointCoords.^2, 1);
signature.coordMin = min(pointCoords, [], 1);
signature.coordMax = max(pointCoords, [], 1);
end
