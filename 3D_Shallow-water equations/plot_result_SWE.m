%% plot_result_v1.m
% Multi-view visualization for saved APcpWENO_3D results.
%
% Each row is one view. Columns show the saved solution components followed
% by shock locations on a light surface.

clear; clc; close all;

%% User settings
cfg = struct();
cfg.resultDir = "";          % empty: use latest Output/APcpWENO_3D_* folder
cfg.mode = "video";       % "snapshot", "play", or "video"
cfg.snapshot = "last";       % "first", "last", or a step number such as 100
cfg.components = "auto";     % "auto", "u", "q1", "q2", "wp", "wm", or string array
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
addpath(fullfile(projectRoot, 'plot_utilities'));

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
cfg.components = chooseComponents(cfg, firstData);
climValues = chooseColorLimits(cfg, firstData);

fprintf('Result folder: %s\n', cfg.resultDir);
fprintf('Frames selected: %d / %d\n', numel(frameIds), numel(stepFiles));
fprintf('Components: %s\n', strjoin(cfg.components, ', '));

%% Create figure
[fig, h, ax] = createMultiViewFigure(cfg, meta, firstData, climValues);
updateMultiViewFigure(cfg, h, ax, meta, firstData, climValues);
drawnow;

%% Show result
switch cfg.mode
    case "snapshot"
        fprintf('Showing %s: t = %.6g, step = %d, shock = %d\n', ...
            stepFiles(frameIds(1)).name, firstData.t, firstData.kt, numel(getShockIndices(firstData)));

    case "play"
        for ii = 1:numel(frameIds)
            data = load(fullfile(cfg.resultDir, stepFiles(frameIds(ii)).name));
            updateMultiViewFigure(cfg, h, ax, meta, data, climValues);
            fprintf('Frame %d/%d: %s | t = %.6g | step = %d | shock = %d\n', ...
                ii, numel(frameIds), stepFiles(frameIds(ii)).name, ...
                data.t, data.kt, numel(getShockIndices(data)));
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
                data.t, data.kt, numel(getShockIndices(data)));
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

function components = chooseComponents(cfg, data)
    requested = string(cfg.components);
    if numel(requested) == 1 && requested == "auto"
        if isfield(data, 'q1') || isfield(data, 'q1Output') || isfield(data, 'Q1plot')
            components = ["q1", "q2"];
        elseif isfield(data, 'u') || isfield(data, 'uOutput') || isfield(data, 'Uplot')
            components = "u";
        else
            error('Cannot infer result type from the selected step file.');
        end
    else
        components = requested;
    end

    supported = ["u", "q1", "q2", "wp", "wm"];
    for k = 1:numel(components)
        if ~any(components(k) == supported)
            error('Unsupported component "%s". Use one of: %s.', ...
                components(k), strjoin(supported, ', '));
        end
    end
end

function climValues = chooseColorLimits(cfg, data)
    switch cfg.colorMode
        case "manual"
            climValues = cfg.manualCLim;
        case "first"
            climValues = cell(numel(cfg.components), 1);
            for componentId = 1:numel(cfg.components)
                values = getSolutionValues(data, cfg.components(componentId));
                climValues{componentId} = padRange([min(values(:)), max(values(:))], 0.02);
            end
        case "auto"
            climValues = [];
        otherwise
            error('Unknown cfg.colorMode: %s', cfg.colorMode);
    end
end

function componentCLim = getComponentCLim(climValues, componentId)
    if isempty(climValues)
        componentCLim = [];
    elseif iscell(climValues)
        componentCLim = climValues{componentId};
    else
        componentCLim = climValues;
    end
end

function label = componentLabel(componentName)
    switch string(componentName)
        case "u"
            label = "solution";
        case "q1"
            label = "q1";
        case "q2"
            label = "q2";
        case "wp"
            label = "wp";
        case "wm"
            label = "wm";
        otherwise
            label = string(componentName);
    end
end

function plotField = componentPlotField(componentName)
    switch string(componentName)
        case "u"
            plotField = 'Uplot';
        case "q1"
            plotField = 'Q1plot';
        case "q2"
            plotField = 'Q2plot';
        case "wp"
            plotField = 'WPplot';
        case "wm"
            plotField = 'WMplot';
        otherwise
            error('Unsupported component "%s".', componentName);
    end
end

function outputField = componentOutputField(componentName)
    switch string(componentName)
        case "u"
            outputField = 'uOutput';
        case "q1"
            outputField = 'q1Output';
        case "q2"
            outputField = 'q2Output';
        case "wp"
            outputField = 'wp';
        case "wm"
            outputField = 'wm';
        otherwise
            error('Unsupported component "%s".', componentName);
    end
end

function rawField = componentRawField(componentName)
    switch string(componentName)
        case "u"
            rawField = 'u';
        case "q1"
            rawField = 'q1';
        case "q2"
            rawField = 'q2';
        case "wp"
            rawField = 'wp';
        case "wm"
            rawField = 'wm';
        otherwise
            error('Unsupported component "%s".', componentName);
    end
end

function shockidx = getShockIndices(data)
    if isfield(data, 'shockidx') && ~isempty(data.shockidx)
        shockidx = data.shockidx;
    elseif isfield(data, 'q1_shockidx') && isfield(data, 'q2_shockidx')
        shockidx = union(data.q1_shockidx, data.q2_shockidx);
    else
        shockidx = [];
    end
end

function [fig, h, ax] = createMultiViewFigure(cfg, meta, data, climValues)
    nViews = numel(cfg.viewNames);
    nComponents = numel(cfg.components);
    nCols = nComponents + 1;
    figWidth = max(1180, 420*nCols);
    fig = figure('Color', 'w', 'Position', [30, 30, figWidth, 340*nViews]);
    layout = tiledlayout(fig, nViews, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');

    h.solution = gobjects(nViews, nComponents);
    h.shock = gobjects(nViews, 1);
    ax.solution = gobjects(nViews, nComponents);
    ax.shock = gobjects(nViews, 1);

    for viewId = 1:nViews
        for componentId = 1:nComponents
            componentName = cfg.components(componentId);
            solutionSurf = getSurfaceValues(meta, data, componentName);
            ax.solution(viewId, componentId) = nexttile(layout, (viewId - 1)*nCols + componentId);
            h.solution(viewId, componentId) = surf(ax.solution(viewId, componentId), ...
                meta.xp, meta.yp, meta.zp, solutionSurf, 'EdgeColor', 'none');
            setupSolutionAxes(ax.solution(viewId, componentId), cfg.viewAngles(viewId, :), ...
                getComponentCLim(climValues, componentId));
        end

        ax.shock(viewId) = nexttile(layout, (viewId - 1)*nCols + nCols);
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
    shockidx = getShockIndices(data);

    for viewId = 1:numel(cfg.viewNames)
        for componentId = 1:numel(cfg.components)
            componentName = cfg.components(componentId);
            solutionSurf = getSurfaceValues(meta, data, componentName);
            set(h.solution(viewId, componentId), 'CData', solutionSurf);

            if cfg.colorMode == "auto"
                clim(ax.solution(viewId, componentId), ...
                    padRange([min(solutionSurf(:)), max(solutionSurf(:))], 0.02));
            else
                componentCLim = getComponentCLim(climValues, componentId);
                if ~isempty(componentCLim)
                    clim(ax.solution(viewId, componentId), double(componentCLim));
                end
            end

            title(ax.solution(viewId, componentId), ...
                sprintf('%s view: %s at t = %.6g, step = %d', ...
                cfg.viewNames(viewId), componentLabel(componentName), data.t, data.kt));
        end

        updateShockPlot(h.shock(viewId), meta, shockidx);

        % title(ax.shock(viewId), sprintf('%s view: shock on surface, count = %d', ...
        %     cfg.viewNames(viewId), numel(shockidx)));
        title(ax.shock(viewId), sprintf('%s view: shock on surface', ...
            cfg.viewNames(viewId)));
    end
end

function solutionSurf = getSurfaceValues(meta, data, componentName)
    plotField = componentPlotField(componentName);
    if isfield(data, plotField) && ~isempty(data.(plotField))
        solutionSurf = double(data.(plotField));
    else
        values = getSolutionValues(data, componentName);
        F = scatteredInterpolant(meta.cpxg(:), meta.cpyg(:), meta.cpzg(:), values(:), ...
            'natural', 'nearest');
        solutionSurf = F(meta.xp, meta.yp, meta.zp);
    end
end

function values = getSolutionValues(data, componentName)
    outputField = componentOutputField(componentName);
    rawField = componentRawField(componentName);
    if isfield(data, outputField) && ~isempty(data.(outputField))
        values = double(data.(outputField));
    elseif isfield(data, rawField) && ~isempty(data.(rawField))
        values = double(data.(rawField));
    else
        error('Step file does not contain %s or %s.', outputField, rawField);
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
