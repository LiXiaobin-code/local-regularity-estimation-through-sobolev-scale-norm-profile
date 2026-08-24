%% Export standalone solution and detection figures for Burgers snapshots.
% This version uses no foliation lines and no 1D profile.
% For each selected time it exports:
%   1) u numerical solution on the torus surface
%   2) regularity-detection points on a gray torus background

clear; clc; close all;

%% Settings
cfg = struct();
cfg.resultDir = "";        % empty: latest Output/APcpWENO_3D_* folder
cfg.snapshotTimes = [1, 5, 10];
cfg.snapshotSteps = [];     % used only when cfg.snapshotTimes is empty
cfg.viewAngle = [-15, 35];
cfg.uColorMode = "first";   % "first", "auto", or "manual"
cfg.uManualCLim = [];
cfg.fig3DPosition = [100, 100, 680, 560];
cfg.figureBackgroundColor = [1, 1, 1];

cfg.axes3DPosition = [0.082, 0.020, 0.82, 0.955];
cfg.colorbarPosition = [0.93, 0.12, 0.035, 0.76];

cfg.detectTorusFaceColor = [0.68, 0.68, 0.68];
cfg.detectTorusEdgeColor = [0.48, 0.48, 0.48];
cfg.detectTorusFaceAlpha = 1.0;
cfg.detectMarkerSize = 5.0;
cfg.detectMarkerFaceColor = [0.02, 0.02, 0.02];
cfg.detectMarkerEdgeColor = 'none';
cfg.detectMarkerAlpha = 0.42;
cfg.detectMaxMarkers = 90000;
cfg.resolution = 600;

%% Paths
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
addpath(fullfile(projectRoot, 'cp_matrices'));
addpath(fullfile(projectRoot, 'surfaces'));

figureDir = fullfile(projectRoot, 'figure');
if ~exist(figureDir, 'dir')
    mkdir(figureDir);
end

if strlength(string(cfg.resultDir)) == 0
    cfg.resultDir = findLatestResultDir(fullfile(projectRoot, 'Output'));
end

metaFile = fullfile(cfg.resultDir, 'meta.mat');
if ~exist(metaFile, 'file')
    error('Cannot find meta.mat in result folder: %s', cfg.resultDir);
end

stepFiles = dir(fullfile(cfg.resultDir, 'step_*.mat'));
if isempty(stepFiles)
    error('No step_*.mat files found in: %s', cfg.resultDir);
end
[~, order] = sort({stepFiles.name});
stepFiles = stepFiles(order);
stepNums = stepNumbers(stepFiles);

if ~isempty(cfg.snapshotTimes)
    frameIds = nearestTimeFrameIds(cfg.resultDir, stepFiles, cfg.snapshotTimes);
elseif isempty(cfg.snapshotSteps)
    frameIds = unique([1, round((numel(stepFiles)+1)/2), numel(stepFiles)], 'stable');
else
    frameIds = nearestStepFrameIds(stepNums, cfg.snapshotSteps);
end

meta = load(metaFile);
firstData = load(fullfile(cfg.resultDir, stepFiles(frameIds(1)).name));
plotCache = buildPlotCache(meta);
uCLim = chooseColorLimits(cfg.uColorMode, cfg.uManualCLim, ...
    getUSurface(meta, firstData, plotCache));

fprintf('Result folder: %s\n', cfg.resultDir);
fprintf('Exporting %d snapshots.\n', numel(frameIds));

for ii = 1:numel(frameIds)
    frameId = frameIds(ii);
    data = load(fullfile(cfg.resultDir, stepFiles(frameId).name));
    uSurf = getUSurface(meta, data, plotCache);

    stepNum = stepNums(frameId);
    tag = sprintf('t%02d_step_%06d', ii, stepNum);

    figSurf = figure('Visible', 'off', 'Position', cfg.fig3DPosition, ...
        'Color', cfg.figureBackgroundColor);
    axSurf = axes(figSurf);
    surf(axSurf, meta.xp, meta.yp, meta.zp, uSurf, 'EdgeColor', 'none');
    setupSurfaceAxes(axSurf, cfg, uCLim);
    % title(axSurf, sprintf('u on surface, t = %.7g', data.t), 'FontWeight', 'bold');

    surfaceFile = fullfile(figureDir, sprintf('C_u_surface_%s.png', tag));
    saveFigureCanvas(figSurf, surfaceFile, cfg.resolution);
    close(figSurf);

    figDetect = figure('Visible', 'off', 'Position', cfg.fig3DPosition, ...
        'Color', cfg.figureBackgroundColor);
    axDetect = axes(figDetect);
    drawDetectionTorus(axDetect, meta, cfg);
    setupDetectionAxes(axDetect, cfg);
    hold(axDetect, 'on');
    shockidx = getShockIndices(data);
    shockidxPlot = sampleDetectionIndices(shockidx, cfg.detectMaxMarkers);
    if ~isempty(shockidxPlot)
        hDetect = scatter3(axDetect, ...
            meta.cpxg(shockidxPlot), meta.cpyg(shockidxPlot), meta.cpzg(shockidxPlot), ...
            cfg.detectMarkerSize, cfg.detectMarkerFaceColor, 'filled', ...
            'MarkerEdgeColor', cfg.detectMarkerEdgeColor);
        hDetect.MarkerFaceAlpha = cfg.detectMarkerAlpha;
        hDetect.MarkerEdgeAlpha = cfg.detectMarkerAlpha;
    end
    hold(axDetect, 'off');
    % title(axDetect, sprintf('regularity detection, t = %.7g, count = %d', ...
    %     data.t, numel(shockidx)), 'FontWeight', 'bold');

    detectFile = fullfile(figureDir, sprintf('C_u_detection_%s.png', tag));
    saveFigureCanvas(figDetect, detectFile, cfg.resolution);
    close(figDetect);

    fprintf('Snapshot %d/%d | %s | t = %.7g | step = %d | shock = %d\n', ...
        ii, numel(frameIds), stepFiles(frameId).name, data.t, data.kt, numel(shockidx));
    fprintf('  %s\n', surfaceFile);
    fprintf('  %s\n', detectFile);
end

%% Local functions
function resultDir = findLatestResultDir(outputRoot)
    if ~exist(outputRoot, 'dir')
        error('Output folder does not exist: %s', outputRoot);
    end

    dirs = dir(fullfile(outputRoot, 'APcpWENO_3D_*'));
    dirs = dirs([dirs.isdir]);
    if isempty(dirs)
        error('No APcpWENO_3D_* result folders found in: %s', outputRoot);
    end

    [~, idx] = max([dirs.datenum]);
    resultDir = fullfile(outputRoot, dirs(idx).name);
end

function nums = stepNumbers(stepFiles)
    nums = zeros(numel(stepFiles), 1);
    for k = 1:numel(stepFiles)
        tok = regexp(stepFiles(k).name, 'step_(\d+)\.mat', 'tokens', 'once');
        nums(k) = str2double(tok{1});
    end
end

function frameIds = nearestStepFrameIds(stepNums, wantedSteps)
    frameIds = zeros(numel(wantedSteps), 1);
    for k = 1:numel(wantedSteps)
        [~, frameIds(k)] = min(abs(stepNums - wantedSteps(k)));
    end
    frameIds = unique(frameIds, 'stable');
end

function frameIds = nearestTimeFrameIds(resultDir, stepFiles, wantedTimes)
    frameIds = zeros(numel(wantedTimes), 1);
    allTimes = zeros(numel(stepFiles), 1);

    for k = 1:numel(stepFiles)
        data = load(fullfile(resultDir, stepFiles(k).name), 't');
        allTimes(k) = data.t;
    end

    for k = 1:numel(wantedTimes)
        [~, frameIds(k)] = min(abs(allTimes - wantedTimes(k)));
    end
    frameIds = unique(frameIds, 'stable');
end

function plotCache = buildPlotCache(meta)
    plotCache = struct();
    queryPoints = [meta.xp(:), meta.yp(:), meta.zp(:)];
    sourcePoints = [meta.cpxg(:), meta.cpyg(:), meta.cpzg(:)];
    plotCache.surfaceNearestIndex = knnsearch(sourcePoints, queryPoints, 'K', 1);
end

function climValues = chooseColorLimits(modeName, manualCLim, values)
    switch modeName
        case "manual"
            climValues = manualCLim;
        case "first"
            climValues = padRange([min(values(:)), max(values(:))], 0.02);
        case "auto"
            climValues = [];
        otherwise
            error('Unknown color mode: %s', modeName);
    end
end

function uSurf = getUSurface(meta, data, plotCache)
    if isfield(data, 'Uplot') && ~isempty(data.Uplot)
        uSurf = double(data.Uplot);
        return;
    end

    values = getFieldValues(data, 'uOutput', 'u');
    uSurf = reshape(values(plotCache.surfaceNearestIndex), size(meta.xp));
end

function values = getFieldValues(data, outputField, rawField)
    if isfield(data, outputField) && ~isempty(data.(outputField))
        values = double(data.(outputField));
    elseif isfield(data, rawField) && ~isempty(data.(rawField))
        values = double(data.(rawField));
    else
        error('Step file does not contain %s or %s.', outputField, rawField);
    end
    values = values(:);
end

function shockidx = getShockIndices(data)
    if isfield(data, 'shockidx') && ~isempty(data.shockidx)
        shockidx = data.shockidx;
    else
        shockidx = [];
    end
    shockidx = shockidx(:);
end

function shockidxPlot = sampleDetectionIndices(shockidx, maxMarkers)
    shockidx = shockidx(:);
    if isempty(shockidx) || numel(shockidx) <= maxMarkers
        shockidxPlot = shockidx;
        return;
    end

    sampleIds = unique(round(linspace(1, numel(shockidx), maxMarkers)));
    shockidxPlot = shockidx(sampleIds);
end

function setupSurfaceAxes(ax, cfg, climValues)
    set(ax, 'Units', 'normalized', 'Position', cfg.axes3DPosition);
    set(ax, 'Color', cfg.figureBackgroundColor);
    axis(ax, 'equal');
    grid(ax, 'on');
    shading(ax, 'interp');
    xlabel(ax, 'x');
    ylabel(ax, 'y');
    zlabel(ax, 'z');
    view(ax, cfg.viewAngle);
    cb = colorbar(ax);
    cb.Units = 'normalized';
    cb.Position = cfg.colorbarPosition;
    colormap(ax, jet(21));
    xlim(ax, [-1.6, 1.6]);
    ylim(ax, [-1.6, 1.6]);
    zlim(ax, [-0.65, 0.65]);
    if ~isempty(climValues)
        clim(ax, double(climValues));
    end
    set(ax, 'FontSize', 10);
    set(ax, 'Units', 'normalized', 'Position', cfg.axes3DPosition);
end

function drawDetectionTorus(ax, meta, cfg)
    hTorus = surf(ax, meta.xp, meta.yp, meta.zp, 0*meta.xp, ...
        'FaceColor', cfg.detectTorusFaceColor, ...
        'FaceAlpha', cfg.detectTorusFaceAlpha, ...
        'EdgeColor', cfg.detectTorusEdgeColor, ...
        'EdgeAlpha', 0.28, ...
        'LineWidth', 0.18, ...
        'FaceLighting', 'gouraud', ...
        'AmbientStrength', 0.62, ...
        'DiffuseStrength', 0.72, ...
        'SpecularStrength', 0.08);
    material(hTorus, 'dull');
    camlight(ax, 'headlight');
end

function setupDetectionAxes(ax, cfg)
    set(ax, 'Units', 'normalized', 'Position', cfg.axes3DPosition);
    set(ax, 'Color', cfg.figureBackgroundColor);
    axis(ax, 'equal');
    grid(ax, 'on');
    shading(ax, 'interp');
    xlabel(ax, 'x');
    ylabel(ax, 'y');
    zlabel(ax, 'z');
    view(ax, cfg.viewAngle);
    colormap(ax, gray(2));
    xlim(ax, [-1.6, 1.6]);
    ylim(ax, [-1.6, 1.6]);
    zlim(ax, [-0.65, 0.65]);
    set(ax, 'FontSize', 10);
    set(ax, 'Units', 'normalized', 'Position', cfg.axes3DPosition);
end

function saveFigureCanvas(fig, fileName, resolution)
    set(fig, 'Color', 'w');
    set(fig, 'PaperPositionMode', 'auto');
    set(fig, 'InvertHardcopy', 'off');
    print(fig, fileName, '-dpng', sprintf('-r%d', resolution));
end

function rangeOut = padRange(rangeIn, frac)
    rangeIn = double(rangeIn);
    width = rangeIn(2) - rangeIn(1);
    if width <= 0 || ~isfinite(width)
        width = max(1, abs(rangeIn(1)));
    end
    rangeOut = rangeIn + frac * width * [-1, 1];
end
