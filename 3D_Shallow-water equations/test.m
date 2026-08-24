%% Export standalone figures for selected SWE snapshots.
% This script follows the first column of plot_result_SWE_v2.m and adds a
% regularity-detection view for paper figures:
%   1) q1 numerical solution on the torus surface
%   2) q1 profile on the selected foliation curve
%   3) regularity-detection points on a gray torus background
% It exports three time snapshots, giving nine image files in ./figure.

clear; clc; close all;

%% Settings
cfg = struct();
cfg.resultDir = "";        % empty: latest Output/APcpWENO_3D_* folder
cfg.snapshotTimes = [0.1, 0.5, 1];
cfg.snapshotSteps = [];     % used only when cfg.snapshotTimes is empty
cfg.viewAngle = [-15, 35];
cfg.foliationLevels = [-2.0,-1.6,-1,-0.4,0.4,1.0,1.6,2.0];
cfg.selectedFoliationLevel = 1.60;
cfg.lineLift = 1.003;
cfg.q1ColorMode = "first"; % "first", "auto", or "manual"
cfg.q1ManualCLim = [];
cfg.q1LineYLim = [0.8, 2.2];
cfg.profileXLim = [];      % empty: use the selected foliation arc-length range
cfg.fig3DPosition = [100, 100, 680, 560];
cfg.figLinePosition = [100, 100, 680, 430];
cfg.figureBackgroundColor = [1, 1, 1];


cfg.axes3DPosition = [0.082, 0.020, 0.82, 0.955];
cfg.colorbarPosition = [0.93, 0.12, 0.035, 0.76];
cfg.axesLinePosition = [0.070, 0.105, 0.910, 0.860];


cfg.detectTorusFaceColor = [0.68, 0.68, 0.68];
cfg.detectTorusEdgeColor = [0.48, 0.48, 0.48];
cfg.detectTorusFaceAlpha = 1.0;
cfg.detectMarkerSize = 5.0;
cfg.detectMarkerFaceColor = [0.02, 0.02, 0.02];
cfg.detectMarkerEdgeColor = 'none';
cfg.detectMarkerAlpha = 0.42;
cfg.detectMaxMarkers = 90000; % plot a stable subset when too many points hide the torus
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
plotCache = buildPlotCache(cfg, meta);
q1CLim = chooseColorLimits(cfg.q1ColorMode, cfg.q1ManualCLim, ...
    getQ1Surface(meta, firstData, plotCache));

fprintf('Result folder: %s\n', cfg.resultDir);
fprintf('Exporting %d snapshots.\n', numel(frameIds));

for ii = 1:numel(frameIds)
    frameId = frameIds(ii);
    data = load(fullfile(cfg.resultDir, stepFiles(frameId).name));
    q1Surf = getQ1Surface(meta, data, plotCache);
    q1Profile = selectedFoliationValues(q1Surf, plotCache);

    stepNum = stepNums(frameId);
    tag = sprintf('t%02d_step_%06d', ii, stepNum);

    figSurf = figure('Visible', 'off', 'Position', cfg.fig3DPosition, ...
        'Color', cfg.figureBackgroundColor);
    axSurf = axes(figSurf);
    surf(axSurf, meta.xp, meta.yp, meta.zp, q1Surf, 'EdgeColor', 'none');
    setupSurfaceAxes(axSurf, cfg, q1CLim);
    hold(axSurf, 'on');
    drawFoliationLines(axSurf, plotCache);
    hold(axSurf, 'off');
    % title(axSurf, sprintf('q1 on surface, t = %.7g', data.t), 'FontWeight', 'bold');

    surfaceFile = fullfile(figureDir, sprintf('q1_surface_%s.png', tag));
    saveFigureCanvas(figSurf, surfaceFile, cfg.resolution);
    % close(figSurf);

    figLine = figure('Visible', 'off', 'Position', cfg.figLinePosition, ...
        'Color', cfg.figureBackgroundColor);
    axLine = axes(figLine);
    plot(axLine, plotCache.selectedLine.s, q1Profile, ...
        'Color', [0.05, 0.15, 0.72], 'LineWidth', 1.8);
    setupLineAxes(axLine, "q1", cfg.q1LineYLim, cfg.profileXLim, cfg.axesLinePosition);
    % title(axLine, sprintf('q1 on selected foliation, t = %.7g', data.t));

    profileFile = fullfile(figureDir, sprintf('q1_profile_%s.png', tag));
    saveFigureCanvas(figLine, profileFile, cfg.resolution);
    % close(figLine);

    figDetect = figure('Visible', 'off', 'Position', cfg.fig3DPosition, ...
        'Color', cfg.figureBackgroundColor);
    axDetect = axes(figDetect);
    % Draw the torus itself as a neutral gray geometry background, then
    % overlay the detected non-smooth/low-regularity points in black.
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

    detectFile = fullfile(figureDir, sprintf('q1_detection_%s.png', tag));
    saveFigureCanvas(figDetect, detectFile, cfg.resolution);
    close(figDetect);

    fprintf('Snapshot %d/%d | %s | t = %.7g | step = %d\n', ...
        ii, numel(frameIds), stepFiles(frameId).name, data.t, data.kt);
    fprintf('  %s\n', surfaceFile);
    fprintf('  %s\n', profileFile);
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

function plotCache = buildPlotCache(cfg, meta)
    plotCache = struct();
    plotCache.thetaVec = linspace(0, 2*pi, size(meta.xp, 1));
    plotCache.phiVec = linspace(0, 2*pi, size(meta.xp, 2));

    queryPoints = [meta.xp(:), meta.yp(:), meta.zp(:)];
    sourcePoints = [meta.cpxg(:), meta.cpyg(:), meta.cpzg(:)];
    plotCache.surfaceNearestIndex = knnsearch(sourcePoints, queryPoints, 'K', 1);

    C = caseVector(meta);
    foliationScalar = C(1).*meta.xp + C(2).*meta.yp + C(3).*meta.zp;
    plotCache.blackLines = contourLinesOnSurface( ...
        meta, plotCache.thetaVec, plotCache.phiVec, foliationScalar, ...
        cfg.foliationLevels, cfg.lineLift, "all");
    selectedLines = contourLinesOnSurface( ...
        meta, plotCache.thetaVec, plotCache.phiVec, foliationScalar, ...
        cfg.selectedFoliationLevel, cfg.lineLift, "longest");

    if isempty(selectedLines)
        error('Could not construct selected foliation for level %.6g.', ...
            cfg.selectedFoliationLevel);
    end
    plotCache.selectedLine = selectedLines(1);
end

function C = caseVector(meta)
    if isfield(meta, 'caseC')
        caseC = string(meta.caseC);
    else
        caseC = "1n10";
    end

    switch caseC
        case "001"
            C = [0, 0, 1];
        case "002"
            C = [0, 0, 2];
        case "005"
            C = [0, 0, 5];
        case "0s1"
            C = [0, 0.4, 1];
        case "011"
            C = [0, 1, 1];
        case "012"
            C = [0, 1, 2];
        case "015"
            C = [0, 1, 5];
        case "100"
            C = [1, 0, 0];
        case "111"
            C = [1, 1, 1];
        case "115"
            C = [1, 1, 5];
        case "1n10"
            C = [1, -1, 0];
        case "110"
            C = [1, 1, 0];
        case "1pi0"
            C = [1, pi, 0];
        otherwise
            C = [1, -1, 0];
    end
end

function lines = contourLinesOnSurface(meta, thetaVec, phiVec, scalarField, levels, lineLift, modeName)
    levelVec = double(levels(:).');
    if isscalar(levelVec)
        levelVec = [levelVec, levelVec];
    end
    Cmat = contourc(phiVec, thetaVec, scalarField, levelVec);
    lines = struct('level', {}, 'phi', {}, 'theta', {}, 'x', {}, 'y', {}, 'z', {}, 's', {});
    col = 1;

    while col < size(Cmat, 2)
        level = Cmat(1, col);
        nPts = Cmat(2, col);
        cols = col + (1:nPts);
        phi = Cmat(1, cols);
        theta = Cmat(2, cols);

        x = interp2(phiVec, thetaVec, meta.xp, phi, theta, 'linear');
        y = interp2(phiVec, thetaVec, meta.yp, phi, theta, 'linear');
        z = interp2(phiVec, thetaVec, meta.zp, phi, theta, 'linear');
        valid = isfinite(x) & isfinite(y) & isfinite(z);

        if nnz(valid) >= 2
            x = lineLift .* x(valid);
            y = lineLift .* y(valid);
            z = lineLift .* z(valid);
            phi = phi(valid);
            theta = theta(valid);
            ds = sqrt(diff(x).^2 + diff(y).^2 + diff(z).^2);

            line = struct();
            line.level = level;
            line.phi = phi;
            line.theta = theta;
            line.x = x;
            line.y = y;
            line.z = z;
            line.s = [0, cumsum(ds)];
            lines(end + 1) = line; %#ok<AGROW>
        end

        col = col + nPts + 1;
    end

    if modeName == "longest" && numel(lines) > 1
        lengths = arrayfun(@(line) line.s(end), lines);
        [~, idx] = max(lengths);
        lines = lines(idx);
    end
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

function q1Surf = getQ1Surface(meta, data, plotCache)
    if isfield(data, 'Q1plot') && ~isempty(data.Q1plot)
        q1Surf = double(data.Q1plot);
        return;
    end

    values = getFieldValues(data, 'q1Output', 'q1');
    q1Surf = reshape(values(plotCache.surfaceNearestIndex), size(meta.xp));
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

function lineHandles = drawFoliationLines(ax, plotCache)
    lineHandles = gobjects(numel(plotCache.blackLines) + 1, 1);
    for k = 1:numel(plotCache.blackLines)
        line = plotCache.blackLines(k);
        lineHandles(k) = plot3(ax, line.x, line.y, line.z, 'k-', 'LineWidth', 1.6);
    end

    line = plotCache.selectedLine;
    lineHandles(end) = plot3(ax, line.x, line.y, line.z, '-', ...
        'Color', [0.35, 0.20, 0.78], 'LineWidth', 4.2);
end

function shockidx = getShockIndices(data)
    if isfield(data, 'shockidx') && ~isempty(data.shockidx)
        shockidx = data.shockidx;
    elseif isfield(data, 'q1_shockidx') && isfield(data, 'q2_shockidx')
        shockidx = union(data.q1_shockidx, data.q2_shockidx);
    elseif isfield(data, 'q1_shockidx') && ~isempty(data.q1_shockidx)
        shockidx = data.q1_shockidx;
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

function values = selectedFoliationValues(surfaceValues, plotCache)
    line = plotCache.selectedLine;
    values = interp2(plotCache.phiVec, plotCache.thetaVec, surfaceValues, ...
        line.phi, line.theta, 'linear');

    if any(~isfinite(values))
        nearestValues = interp2(plotCache.phiVec, plotCache.thetaVec, surfaceValues, ...
            line.phi, line.theta, 'nearest');
        values(~isfinite(values)) = nearestValues(~isfinite(values));
    end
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

function setupLineAxes(ax, yName, yLimits, xLimits, axesPosition)
    set(ax, 'Units', 'normalized', 'Position', axesPosition);
    set(ax, 'Color', 'w');
    grid(ax, 'on');
    xlabel(ax, 's');
    ylabel(ax, yName);
    if isempty(xLimits)
        lineObjs = findobj(ax, 'Type', 'Line');
        if isempty(lineObjs)
            xLimits = [0, 1];
        else
            xData = lineObjs(1).XData;
            xLimits = [min(xData), max(xData)];
            if xLimits(1) == xLimits(2)
                xLimits = xLimits + [-0.5, 0.5];
            end
        end
    end
    xlim(ax, xLimits);
    if ~isempty(yLimits)
        ylim(ax, yLimits);
    end
    set(ax, 'FontSize', 10);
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
