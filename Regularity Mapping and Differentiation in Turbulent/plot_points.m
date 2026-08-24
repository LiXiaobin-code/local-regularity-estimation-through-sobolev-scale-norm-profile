function plot_points(points, filename)
% Plot one set of flagged points.

fig = figure('Visible', 'off');
hold on;

domain = [1, -0.01; -0.01, -0.01; -0.01, 6.01; ...
    15.01, 6.01; 15.01, -1.41];

patch(domain(:, 1), domain(:, 2), [0.9, 0.9, 0.9], ...
    'EdgeColor', [0.9, 0.9, 0.9], 'LineWidth', 0.001);
scatter(points(:, 1), points(:, 2), 2, 'k', 'filled');

axis tight off;
xl = xlim;
yl = ylim;
pad = 0.01;
box_x = [xl(1)-pad, xl(2)+pad, xl(2)+pad, xl(1)-pad];
box_y = [yl(1)-pad, yl(1)-pad, yl(2)+pad, yl(2)+pad];
mask = polyshape({box_x, domain(:, 1)'}, {box_y, domain(:, 2)'});
plot(mask, 'FaceColor', 'w', 'EdgeColor', 'none');

xlim([-0.01, 15.01]);
ylim([-1.41, 6.01]);
set(fig, 'Color', [0.9, 0.9, 0.9]);

exportgraphics(fig, filename, 'Resolution', 400, 'BackgroundColor', 'w');
close(fig);
end
