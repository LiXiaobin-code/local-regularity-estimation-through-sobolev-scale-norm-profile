%% plot_result_v2.m
% Multi-view visualization for saved APcpWENO_3D results.
%
% Each row is one view:
%   left  - numerical solution on the surface, using colormap(jet(21))
%   right - shock locations plotted on a light surface, using bright markers

clear; clc; close all;

%% User settings
cfg = struct();
cfg.resultDir = "";          % empty: use latest Output/APcpWENO_3D_* folder
cfg.mode = "video";       % "snapshot", "play", or "video"
cfg.snapshot = "last";       % "first", "last", or a step number such as 100
cfg.frameStride = 1;
cfg.includeLastFrame = true;
cfg.pauseSeconds = 0.05;

% Views chosen to make comparison with manuscript/PDF figures easier.
cfg.viewNames = ["front", "top", "back"];
cfg.viewAngles = [-15, 40; 0, 90; 200, 35];

% Shock markers: black is hard to see on jet, so use bright yellow with edge.
cfg.shockMarkerSize = 5;
cfg.shockMarkerFaceColor = [0, 0, 0];
cfg.shockMarkerEdgeColor = [0, 0, 0];
cfg.colorMode = "auto";      % "auto", "first", or "manual"
cfg.manualCLim = [];

cfg.videoFile = "";          % empty: save APcpWENO_3D_multiview.mp4 in result folder
cfg.frameRate = 10;
cfg.videoQuality = 95;

%% Paths and result folder
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
addpath(fullfile(projectRoot, 'cp_matrices'));
addpath(fullfile(projectRoot, 'surfaces'));
% addpath(fullfile(projectRoot, 'plot_utilities'));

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
climValues = chooseColorLimits(cfg, firstData);

fprintf('Result folder: %s\n', cfg.resultDir);
fprintf('Frames selected: %d / %d\n', numel(frameIds), numel(stepFiles));

%% Create figure
[fig, h, ax] = createMultiViewFigure(cfg, meta, firstData, climValues);
updateMultiViewFigure(cfg, h, ax, meta, firstData, climValues);
drawnow;

%% Show result
switch cfg.mode
    case "snapshot"
        fprintf('Showing %s: t = %.6g, step = %d, shock = %d\n', ...
            stepFiles(frameIds(1)).name, firstData.t, firstData.kt, numel(firstData.shockidx));

    case "play"
        for ii = 1:numel(frameIds)
            data = load(fullfile(cfg.resultDir, stepFiles(frameIds(ii)).name));
            updateMultiViewFigure(cfg, h, ax, meta, data, climValues);
            fprintf('Frame %d/%d: %s | t = %.6g | step = %d | shock = %d\n', ...
                ii, numel(frameIds), stepFiles(frameIds(ii)).name, ...
                data.t, data.kt, numel(data.shockidx));
            drawnow;
            pause(cfg.pauseSeconds);
        end

    case "video"
        if strlength(string(cfg.videoFile)) == 0
            cfg.videoFile = fullfile(cfg.resultDir, 'APcpWENO_3D_multiview01.mp4');
        end

        writer = VideoWriter(cfg.videoFile, 'MPEG-4');
        writer.FrameRate = cfg.frameRate;
        writer.Quality = cfg.videoQuality;
        open(writer);
        cleanupObj = onCleanup(@() close(writer));

        for ii = 1:numel(frameIds)
            data = load(fullfile(cfg.resultDir, stepFiles(frameIds(ii)).name));
            updateMultiViewFigure(cfg, h, ax, meta, data, climValues);
            fprintf('Video frame %d/%d: %s | t = %.6g | step = %d | shock = %d\n', ...
                ii, numel(frameIds), stepFiles(frameIds(ii)).name, ...
                data.t, data.kt, numel(data.shockidx));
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

function climValues = chooseColorLimits(cfg, data)
    switch cfg.colorMode
        case "manual"
            climValues = cfg.manualCLim;
        case "first"
            values = getSolutionValues(data);
            climValues = padRange([min(values(:)), max(values(:))], 0.02);
        case "auto"
            climValues = [];
        otherwise
            error('Unknown cfg.colorMode: %s', cfg.colorMode);
    end
end

function [fig, h, ax] = createMultiViewFigure(cfg, meta, data, climValues)
    nViews = numel(cfg.viewNames);
    fig = figure('Color', 'w', 'Position', [30, 30, 1180, 340*nViews]);
    layout = tiledlayout(fig, nViews, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    solutionSurf = getSurfaceValues(meta, data);
    h.solution = gobjects(nViews, 1);
    h.shock = gobjects(nViews, 1);
    ax.solution = gobjects(nViews, 1);
    ax.shock = gobjects(nViews, 1);

    for viewId = 1:nViews
        ax.solution(viewId) = nexttile(layout, 2*viewId - 1);
        h.solution(viewId) = surf(ax.solution(viewId), ...
            meta.xp, meta.yp, meta.zp, solutionSurf, 'EdgeColor', 'none');
        setupSolutionAxes(ax.solution(viewId), cfg.viewAngles(viewId, :), climValues);

        ax.shock(viewId) = nexttile(layout, 2*viewId);
        surf(ax.shock(viewId), meta.xp, meta.yp, meta.zp, ...
            0*meta.xp, 'EdgeColor', 'none', ...
            'FaceColor', [0.86, 0.86, 0.86], 'FaceAlpha', 1);
        hold(ax.shock(viewId), 'on');
        h.shock(viewId) = scatter3(ax.shock(viewId), nan, nan, nan, ...
            cfg.shockMarkerSize, cfg.shockMarkerFaceColor, 'filled', ...
            'MarkerEdgeColor', cfg.shockMarkerEdgeColor, 'LineWidth', 0.6);
        hold(ax.shock(viewId), 'off');
        setupShockAxes(ax.shock(viewId), cfg.viewAngles(viewId, :));
    end

    colormap(fig, jet(21));
end

function updateMultiViewFigure(cfg, h, ax, meta, data, climValues)
    solutionSurf = getSurfaceValues(meta, data);

    for viewId = 1:numel(cfg.viewNames)
        set(h.solution(viewId), 'CData', solutionSurf);

        if cfg.colorMode == "auto"
            clim(ax.solution(viewId), padRange([min(solutionSurf(:)), max(solutionSurf(:))], 0.02));
        elseif ~isempty(climValues)
            clim(ax.solution(viewId), double(climValues));
        end

        updateShockPlot(h.shock(viewId), meta, data.shockidx);

        title(ax.solution(viewId), sprintf('%s view: solution at t = %.6g, step = %d', ...
            cfg.viewNames(viewId), data.t, data.kt));
        title(ax.shock(viewId), sprintf('%s view: shock on surface, count = %d', ...
            cfg.viewNames(viewId), numel(data.shockidx)));
    end
end

function solutionSurf = getSurfaceValues(meta, data)
    if isfield(data, 'Uplot') && ~isempty(data.Uplot)
        solutionSurf = double(data.Uplot);
    else
        values = getSolutionValues(data);
        F = scatteredInterpolant(meta.cpxg(:), meta.cpyg(:), meta.cpzg(:), values(:), ...
            'natural', 'nearest');
        solutionSurf = F(meta.xp, meta.yp, meta.zp);
    end
end

function values = getSolutionValues(data)
    if isfield(data, 'uOutput') && ~isempty(data.uOutput)
        values = double(data.uOutput);
    elseif isfield(data, 'u') && ~isempty(data.u)
        values = double(data.u);
    else
        error('Step file does not contain uOutput or u.');
    end
end

function updateShockPlot(hShock, meta, shockidx)
    if isempty(shockidx)
        set(hShock, 'XData', nan, 'YData', nan, 'ZData', nan);
        return;
    end

    set(hShock, ...
        'XData', meta.cpxg(shockidx), ...
        'YData', meta.cpyg(shockidx), ...
        'ZData', meta.cpzg(shockidx));
end

function setupSolutionAxes(ax, viewAngle, climValues)
    axis(ax, 'equal');
    grid(ax, 'on');
    shading(ax, 'interp');
    xlabel(ax, 'x');
    ylabel(ax, 'y');
    zlabel(ax, 'z');
    view(ax, viewAngle);
    colorbar(ax);
    colormap(ax, jet(21));
    if ~isempty(climValues)
        clim(ax, double(climValues));
    end
    set(ax, 'FontSize', 12);
end

function setupShockAxes(ax, viewAngle)
    axis(ax, 'equal');
    grid(ax, 'on');
    xlabel(ax, 'x');
    ylabel(ax, 'y');
    zlabel(ax, 'z');
    view(ax, viewAngle);
    xlim(ax, [-1.6, 1.6]);
    ylim(ax, [-1.6, 1.6]);
    zlim(ax, [-0.6, 0.6]);
    set(ax, 'FontSize', 12);
end

function rangeOut = padRange(rangeIn, frac)
    rangeIn = double(rangeIn);
    width = rangeIn(2) - rangeIn(1);
    if width <= 0 || ~isfinite(width)
        width = max(1, abs(rangeIn(1)));
    end
    rangeOut = rangeIn + frac * width * [-1, 1];
end
