%% plot_result_v4.m
% Four-panel video in the style of q1/wp surface + selected foliation plots.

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
cfg.selectedRow = 103;       % purple foliation row on xp/yp/zp
cfg.blackLineStride = 16;
cfg.lineLift = 1.003;        % small radial lift to keep lines visible

cfg.q1ColorMode = "auto";    % "auto", "first", or "manual"
cfg.wpColorMode = "auto";
cfg.q1ManualCLim = [];
cfg.wpManualCLim = [];

cfg.videoFile = "";          % empty: save APcpWENO_3D_foliation_v4.mp4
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
            cfg.videoFile = fullfile(cfg.resultDir, 'APcpWENO_3D_foliation_v4.mp4');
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
    plotCache.selectedRow = min(max(1, round(cfg.selectedRow)), size(meta.xp, 1));
    plotCache.blackRows = unique([1:cfg.blackLineStride:size(meta.xp, 1), size(meta.xp, 1)]);

    queryPoints = [meta.xp(:), meta.yp(:), meta.zp(:)];
    sourcePoints = [meta.cpxg(:), meta.cpyg(:), meta.cpzg(:)];
    plotCache.surfaceNearestIndex = knnsearch(sourcePoints, queryPoints, 'K', 1);

    [plotCache.lineX, plotCache.lineY, plotCache.lineZ] = liftSurfaceLines( ...
        meta.xp, meta.yp, meta.zp, cfg.lineLift);

    row = plotCache.selectedRow;
    x = plotCache.lineX(row, :);
    y = plotCache.lineY(row, :);
    z = plotCache.lineZ(row, :);
    ds = sqrt(diff(x).^2 + diff(y).^2 + diff(z).^2);
    plotCache.selectedS = [0, cumsum(ds)];
end

function [xLift, yLift, zLift] = liftSurfaceLines(x, y, z, scale)
    xLift = scale .* x;
    yLift = scale .* y;
    zLift = scale .* z;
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
    fig = figure('Color', [0.70, 0.70, 0.70], 'Position', [40, 40, 1040, 760]);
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
    h.q1Line = plot(ax.q1Line, plotCache.selectedS, q1Surf(plotCache.selectedRow, :), ...
        'Color', [0.05, 0.15, 0.72], 'LineWidth', 1.5);
    setupLineAxes(ax.q1Line, "q1");

    ax.wpLine = nexttile(layout, 4);
    h.wpLine = plot(ax.wpLine, plotCache.selectedS, wpSurf(plotCache.selectedRow, :), ...
        'Color', [0.05, 0.15, 0.72], 'LineWidth', 1.5);
    setupLineAxes(ax.wpLine, "wp");
end

function updateFoliationFigure(cfg, h, ax, meta, data, plotCache, q1CLim, wpCLim)
    q1Surf = getQ1Surface(meta, data, plotCache);
    wpSurf = getWpSurface(meta, data, plotCache);

    set(h.q1Surface, 'CData', q1Surf);
    set(h.wpSurface, 'CData', wpSurf);
    set(h.q1Line, 'YData', q1Surf(plotCache.selectedRow, :));
    set(h.wpLine, 'YData', wpSurf(plotCache.selectedRow, :));

    applyColorLimits(ax.q1Surface, cfg.q1ColorMode, q1CLim, q1Surf);
    applyColorLimits(ax.wpSurface, cfg.wpColorMode, wpCLim, wpSurf);
    applyLineLimits(ax.q1Line, q1Surf(plotCache.selectedRow, :));
    applyLineLimits(ax.wpLine, wpSurf(plotCache.selectedRow, :));

    title(ax.q1Surface, sprintf('q1 on surface at t = %.7g', data.t), 'FontWeight', 'bold');
    title(ax.wpSurface, sprintf('wp on surface at t = %.7g', data.t), 'FontWeight', 'bold');
    title(ax.q1Line, sprintf('q1 on selected foliation at t = %.7g', data.t));
    title(ax.wpLine, sprintf('wp on selected foliation at t = %.7g', data.t));
end

function q1Surf = getQ1Surface(meta, data, plotCache)
    if isfield(data, 'Uplot') && ~isempty(data.Uplot)
        q1Surf = double(data.Uplot);
        return;
    end

    values = getFieldValues(data, 'u');
    q1Surf = reshape(values(plotCache.surfaceNearestIndex), size(meta.xp));
end

function wpSurf = getWpSurface(meta, data, plotCache)
    values = getFieldValues(data, 'uOutput');
    wpSurf = reshape(values(plotCache.surfaceNearestIndex), size(meta.xp));
end

function values = getFieldValues(data, preferredField)
    if isfield(data, preferredField) && ~isempty(data.(preferredField))
        values = double(data.(preferredField));
    elseif isfield(data, 'uOutput') && ~isempty(data.uOutput)
        values = double(data.uOutput);
    elseif isfield(data, 'u') && ~isempty(data.u)
        values = double(data.u);
    else
        error('Step file does not contain uOutput or u.');
    end
    values = values(:);
end

function lineHandles = drawFoliationLines(ax, plotCache)
    lineHandles = gobjects(numel(plotCache.blackRows) + 1, 1);
    for k = 1:numel(plotCache.blackRows)
        row = plotCache.blackRows(k);
        lineHandles(k) = plot3(ax, plotCache.lineX(row, :), plotCache.lineY(row, :), ...
            plotCache.lineZ(row, :), 'k-', 'LineWidth', 1.6);
    end

    row = plotCache.selectedRow;
    lineHandles(end) = plot3(ax, plotCache.lineX(row, :), plotCache.lineY(row, :), ...
        plotCache.lineZ(row, :), '-', 'Color', [0.35, 0.20, 0.78], 'LineWidth', 4.2);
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
    set(ax, 'Color', [0.70, 0.70, 0.70], 'FontSize', 10);
end

function setupLineAxes(ax, yName)
    grid(ax, 'on');
    xlabel(ax, 's');
    ylabel(ax, yName);
    xlim(ax, [0, 6]);
    set(ax, 'Color', [0.70, 0.70, 0.70], 'FontSize', 10);
end

function applyColorLimits(ax, modeName, fixedCLim, values)
    if modeName == "auto"
        clim(ax, padRange([min(values(:)), max(values(:))], 0.02));
    elseif ~isempty(fixedCLim)
        clim(ax, double(fixedCLim));
    end
end

function applyLineLimits(ax, values)
    ylim(ax, padRange([min(values(:)), max(values(:))], 0.08));
end

function rangeOut = padRange(rangeIn, frac)
    rangeIn = double(rangeIn);
    width = rangeIn(2) - rangeIn(1);
    if width <= 0 || ~isfinite(width)
        width = max(1, abs(rangeIn(1)));
    end
    rangeOut = rangeIn + frac * width * [-1, 1];
end
