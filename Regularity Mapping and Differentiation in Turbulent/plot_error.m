function plot_error(points, error_value, filename, limits)
% Plot the pointwise relative error on a log scale.

log_error = log10(max(error_value, 10^limits(1)));
log_error = min(max(log_error, limits(1)), limits(2));

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 550, 400]);
ax = axes(fig);

scatter3(ax, points(:, 1), points(:, 2), log_error, 1, log_error, 'filled');
view(ax, [0, 90]);
axis(ax, 'tight', 'off');
xlim(ax, [-0.05, 15.05]);
ylim(ax, [-1.45, 6.05]);
clim(ax, limits);
colormap(ax, 'jet');

ax.Units = 'normalized';
ax.Position = [0.001, 0.02, 0.88, 0.95];
cb = colorbar(ax, 'Position', [0.89, 0.024, 0.04, 0.94]);
cb.Ticks = limits(1):limits(2);
cb.TickLabels = arrayfun(@(k) sprintf('10^{%d}', k), ...
    limits(1):limits(2), 'UniformOutput', false);
cb.TickLabelInterpreter = 'tex';
cb.FontName = 'Times New Roman';
cb.FontSize = 13;
cb.FontWeight = 'bold';
cb.TickDirection = 'in';

print(fig, filename, '-dpng', '-r180');
close(fig);
end
