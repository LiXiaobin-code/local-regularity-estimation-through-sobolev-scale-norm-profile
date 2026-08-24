function plot_field(points, values, filename, color_limits, ticks, tick_labels)
% Plot a scalar field on the scattered points.

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 550, 400]);
ax = axes(fig);

scatter3(ax, points(:, 1), points(:, 2), values, 1, values, 'filled');
view(ax, [0, 90]);
axis(ax, 'tight', 'off');
xlim(ax, [-0.05, 15.05]);
ylim(ax, [-1.45, 6.05]);
colormap(ax, 'jet');

if ~isempty(color_limits)
    clim(ax, color_limits);
end

ax.Units = 'normalized';
ax.Position = [0.001, 0.02, 0.88, 0.95];

cb = colorbar(ax, 'Position', [0.89, 0.024, 0.04, 0.94]);
cb.FontName = 'Times New Roman';
cb.FontSize = 13;
cb.TickDirection = 'in';

if ~isempty(ticks)
    cb.Ticks = ticks;
end
if ~isempty(tick_labels)
    cb.TickLabels = tick_labels;
    cb.TickLabelInterpreter = 'tex';
end

print(fig, filename, '-dpng', '-r180');
close(fig);
end
