function plot_derivative(points, values, filename, limit)
% Plot a derivative field with seven color bands.

values = min(max(values, -limit + 0.1), limit - 0.1);
colors = jet(7);
edges = linspace(-limit, limit, 8);
[~, bins] = histc(values, edges);

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 550, 400]);
ax = axes(fig);
hold(ax, 'on');

for i = 1:7
    idx = bins == i;
    scatter3(ax, points(idx, 1), points(idx, 2), values(idx), 2, ...
        repmat(colors(i, :), nnz(idx), 1), 'filled', ...
        'MarkerEdgeColor', 'none');
end

view(ax, [0, 90]);
axis(ax, 'tight', 'off');
xlim(ax, [-0.05, 15.05]);
ylim(ax, [-1.45, 6.05]);
clim(ax, [-limit, limit]);
colormap(ax, colors);

ax.Units = 'normalized';
ax.Position = [0.001, 0.02, 0.88, 0.95];
cb = colorbar(ax, 'Position', [0.89, 0.024, 0.04, 0.94]);
cb.Ticks = -limit:30:limit;
cb.FontName = 'Times New Roman';
cb.FontSize = 13;
cb.TickDirection = 'in';

print(fig, filename, '-dpng', '-r180');
close(fig);
end
