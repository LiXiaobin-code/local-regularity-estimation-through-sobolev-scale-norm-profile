%% 
% Four-panel video for reduced shallow-water q1/wp surface + selected foliation plots.

clear; clc; close all;

%% User settings
cfg = struct();
cfg.resultDir = "";          % empty: use latest Output/APcpWENO_3D_* folder
cfg.mode = "video";          % "snapshot", "play", or "video"
cfg.snapshot = "last";       % "first", "last", or a step number such as 100
cfg.frameStride = 1;
cfg.includeLastFrame = true;
cfg.pauseSeconds = 0.05;

cfg.viewAngle = [-15, 35];
cfg.foliationLevels = [-2.0,-1.6,-1,-0.4,0.4,1.0,1.6,2.0];
cfg.selectedFoliationLevel = 1.60;
cfg.lineLift = 1.003;        % small radial lift to keep lines visible

cfg.q1ColorMode = "first";   % "auto", "first", or "manual"
cfg.wpColorMode = "first";
cfg.q1ManualCLim = [];
cfg.wpManualCLim = [];
cfg.q1LineYLim = [0.8, 2.2];
cfg.wpLineYLim = [5.8, 9.0];

cfg.videoFile = "";          % empty: save APcpWENO_3D_SWE_foliation_v4.mp4
cfg.frameRate = 10;
cfg.videoQuality = 95;

%% Paths and result folder
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
addpath(fullfile(projectRoot, 'cp_matrices'));
addpath(fullfile(projectRoot, 'surfaces'));

if strlength(cfg.resultDir) == 0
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

meta = load(metaFile);
frameIds = chooseFrameIds(cfg, stepFiles);
firstData = load(fullfile(cfg.resultDir, stepFiles(frameIds(1)).name));

plotCache = buildPlotCache(cfg, meta);
q1CLim = chooseColorLimits(cfg.q1ColorMode, cfg.q1ManualCLim, getQ1Surface(meta, firstData, plotCache));
wpCLim = chooseColorLimits(cfg.wpColorMode, cfg.wpManualCLim, getWpSurface(meta, firstData, plotCache));

fprintf('Result folder: %s\n', cfg.resultDir);
fprintf('Frames selected: %d / %d\n', numel(frameIds), numel(stepFiles));

%% Create figure
[fig, h, ax] = createFoliationFigure(cfg, meta, firstData, plotCache, q1CLim, wpCLim);
updateFoliationFigure(cfg, h, ax, meta, firstData, plotCache, q1CLim, wpCLim);
drawnow;

%% Show result
switch cfg.mode
    case "snapshot"
        fprintf('Showing %s: t = %.6g, step = %d\n', ...
            stepFiles(frameIds(1)).name, firstData.t, firstData.kt);

    case "play"
        for ii = 1:numel(frameIds)
            data = load(fullfile(cfg.resultDir, stepFiles(frameIds(ii)).name));
            updateFoliationFigure(cfg, h, ax, meta, data, plotCache, q1CLim, wpCLim);
            fprintf('Frame %d/%d: %s | t = %.6g | step = %d\n', ...
                ii, numel(frameIds), stepFiles(frameIds(ii)).name, data.t, data.kt);
            drawnow;
            pause(cfg.pauseSeconds);
        end

    case "video"
        if strlength(string(cfg.videoFile)) == 0
            cfg.videoFile = fullfile(cfg.resultDir, 'APcpWENO_3D_SWE_foliation_v4.mp4');
        end

        writer = VideoWriter(cfg.videoFile, 'MPEG-4');
        writer.FrameRate = cfg.frameRate;
        writer.Quality = cfg.videoQuality;
        open(writer);
        cleanupObj = onCleanup(@() close(writer));

        for ii = 1:numel(frameIds)
            data = load(fullfile(cfg.resultDir, stepFiles(frameIds(ii)).name));
            updateFoliationFigure(cfg, h, ax, meta, data, plotCache, q1CLim, wpCLim);
            fprintf('Video frame %d/%d: %s | t = %.6g | step = %d\n', ...
                ii, numel(frameIds), stepFiles(frameIds(ii)).name, data.t, data.kt);
            drawnow;
            writeVideo(writer, getframe(fig));
        end

        clear cleanupObj;
        fprintf('Video saved: %s\n', cfg.videoFile);

    otherwise
        error('Unknown cfg.mode: %s', cfg.mode);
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

function frameIds = chooseFrameIds(cfg, stepFiles)
    nFrames = numel(stepFiles);

    switch cfg.mode
        case "snapshot"
            if cfg.snapshot == "first"
                frameIds = 1;
            elseif cfg.snapshot == "last"
                frameIds = nFrames;
            else
                wantedStep = round(double(cfg.snapshot));
                stepNums = zeros(nFrames, 1);
                for k = 1:nFrames
                    tok = regexp(stepFiles(k).name, 'step_(\d+)\.mat', 'tokens', 'once');
                    stepNums(k) = str2double(tok{1});
                end
                [~, frameIds] = min(abs(stepNums - wantedStep));
            end

        case {"play", "video"}
            stride = max(1, round(cfg.frameStride));
            frameIds = 1:stride:nFrames;
            if cfg.includeLastFrame && frameIds(end) ~= nFrames
                frameIds(end + 1) = nFrames;
            end

        otherwise
            error('Unknown cfg.mode: %s', cfg.mode);
    end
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
        error('Could not construct selected foliation for level %.6g.', cfg.selectedFoliationLevel);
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

function [fig, h, ax] = createFoliationFigure(cfg, meta, data, plotCache, q1CLim, wpCLim)
    fig = figure('Position', [40, 40, 1040, 760]);
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    q1Surf = getQ1Surface(meta, data, plotCache);
    wpSurf = getWpSurface(meta, data, plotCache);

    ax.q1Surface = nexttile(layout, 1);
    h.q1Surface = surf(ax.q1Surface, meta.xp, meta.yp, meta.zp, q1Surf, 'EdgeColor', 'none');
    setupSurfaceAxes(ax.q1Surface, cfg.viewAngle, q1CLim);
    hold(ax.q1Surface, 'on');
    h.q1Lines = drawFoliationLines(ax.q1Surface, plotCache);
    hold(ax.q1Surface, 'off');

    ax.wpSurface = nexttile(layout, 2);
    h.wpSurface = surf(ax.wpSurface, meta.xp, meta.yp, meta.zp, wpSurf, 'EdgeColor', 'none');
    setupSurfaceAxes(ax.wpSurface, cfg.viewAngle, wpCLim);
    hold(ax.wpSurface, 'on');
    h.wpLines = drawFoliationLines(ax.wpSurface, plotCache);
    hold(ax.wpSurface, 'off');

    ax.q1Line = nexttile(layout, 3);
    h.q1Line = plot(ax.q1Line, plotCache.selectedLine.s, selectedFoliationValues(q1Surf, plotCache), ...
        'Color', [0.05, 0.15, 0.72], 'LineWidth', 1.5);
    setupLineAxes(ax.q1Line, "q1", cfg.q1LineYLim);

    ax.wpLine = nexttile(layout, 4);
    h.wpLine = plot(ax.wpLine, plotCache.selectedLine.s, selectedFoliationValues(wpSurf, plotCache), ...
        'Color', [0.05, 0.15, 0.72], 'LineWidth', 1.5);
    setupLineAxes(ax.wpLine, "wp", cfg.wpLineYLim);
end

function updateFoliationFigure(cfg, h, ax, meta, data, plotCache, q1CLim, wpCLim)
    q1Surf = getQ1Surface(meta, data, plotCache);
    wpSurf = getWpSurface(meta, data, plotCache);

    set(h.q1Surface, 'CData', q1Surf);
    set(h.wpSurface, 'CData', wpSurf);
    q1Selected = selectedFoliationValues(q1Surf, plotCache);
    wpSelected = selectedFoliationValues(wpSurf, plotCache);
    set(h.q1Line, 'YData', q1Selected);
    set(h.wpLine, 'YData', wpSelected);

    applyColorLimits(ax.q1Surface, cfg.q1ColorMode, q1CLim, q1Surf);
    applyColorLimits(ax.wpSurface, cfg.wpColorMode, wpCLim, wpSurf);
    applyLineLimits(ax.q1Line, cfg.q1LineYLim, q1Selected);
    applyLineLimits(ax.wpLine, cfg.wpLineYLim, wpSelected);

    title(ax.q1Surface, sprintf('q1 on surface at t = %.7g', data.t), 'FontWeight', 'bold');
    title(ax.wpSurface, sprintf('wp on surface at t = %.7g', data.t), 'FontWeight', 'bold');
    title(ax.q1Line, sprintf('q1 on selected foliation at t = %.7g', data.t));
    title(ax.wpLine, sprintf('wp on selected foliation at t = %.7g', data.t));
end

function q1Surf = getQ1Surface(meta, data, plotCache)
    if isfield(data, 'Q1plot') && ~isempty(data.Q1plot)
        q1Surf = double(data.Q1plot);
        return;
    end

    values = getFieldValues(data, 'q1Output', 'q1');
    q1Surf = reshape(values(plotCache.surfaceNearestIndex), size(meta.xp));
end

function wpSurf = getWpSurface(meta, data, plotCache)
    if isfield(data, 'WPplot') && ~isempty(data.WPplot)
        wpSurf = double(data.WPplot);
        return;
    end

    values = getFieldValues(data, 'wp', 'wp');
    wpSurf = reshape(values(plotCache.surfaceNearestIndex), size(meta.xp));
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

function setupSurfaceAxes(ax, viewAngle, climValues)
    axis(ax, 'equal');
    grid(ax, 'on');
    shading(ax, 'interp');
    xlabel(ax, 'x');
    ylabel(ax, 'y');
    zlabel(ax, 'z');
    view(ax, viewAngle);
    colorbar(ax);
    colormap(ax, jet(21));
    xlim(ax, [-1.6, 1.6]);
    ylim(ax, [-1.6, 1.6]);
    zlim(ax, [-0.65, 0.65]);
    if ~isempty(climValues)
        clim(ax, double(climValues));
    end
    set(ax, 'FontSize', 10);
end

function setupLineAxes(ax, yName, yLimits)
    grid(ax, 'on');
    xlabel(ax, 's');
    ylabel(ax, yName);
    xlim(ax, [0, 6]);
    if ~isempty(yLimits)
        ylim(ax, yLimits);
    end
    set(ax, 'FontSize', 10);
end

function applyColorLimits(ax, modeName, fixedCLim, values)
    if modeName == "auto"
        clim(ax, padRange([min(values(:)), max(values(:))], 0.02));
    elseif ~isempty(fixedCLim)
        clim(ax, double(fixedCLim));
    end
end

function applyLineLimits(ax, fixedYLim, values)
    if ~isempty(fixedYLim)
        ylim(ax, fixedYLim);
    else
        ylim(ax, padRange([min(values(:)), max(values(:))], 0.08));
    end
end

function rangeOut = padRange(rangeIn, frac)
    rangeIn = double(rangeIn);
    width = rangeIn(2) - rangeIn(1);
    if width <= 0 || ~isfinite(width)
        width = max(1, abs(rangeIn(1)));
    end
    rangeOut = rangeIn + frac * width * [-1, 1];
end
