clear; clc; close all;
P = [0.3398 0.2690; 0.2873 0.5597; 0.1709 0.9448; 0.3993 0.7145; 0.6976 0.6792;
     0.2037 0.9594; 0.6663 0.7753; 0.4431 0.6077; 0.4333 0.9480; 0.1752 0.0596;
     0.1932 0.2687; 0.6164 0.9867; 0.6800 0.2500; 0.5000 0.2000; 0.8000 0.6000];
z = [0.5, 0.5];
n = size(P, 1);
dist = sqrt(sum((P - z).^2, 2));
[~, order] = sort(dist);
covered = false;
for k = 3:n
    subset = P(order(1:k), :);
    K = convhull(subset(:, 1), subset(:, 2));
    figure; hold on; axis equal; box on;
    plot(P(:, 1), P(:, 2), 'bo', 'MarkerFaceColor', 'b');
    plot(subset(:, 1), subset(:, 2), 'o', 'MarkerSize', 9, 'LineWidth', 2, 'MarkerEdgeColor', [0.2 0.6 1], 'MarkerFaceColor', [0.5 0.8 1]);
    for j = 1:k
        text(subset(j, 1) + 0.02, subset(j, 2) + 0.02, sprintf('%d', j), 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'FontWeight', 'bold', 'FontSize', 12, 'Color', 'k', 'FontName', 'Times New Roman');
    end
    fill(subset(K, 1), subset(K, 2), [0.5 0.5 0.5], 'FaceAlpha', 0.2, 'EdgeColor', [0.5 0.5 0.5], 'LineWidth', 1.5);
    plot(z(1), z(2), 'p', 'MarkerEdgeColor', 'w', 'MarkerFaceColor', 'r', 'MarkerSize', 15);
    text(z(1)+0.01, z(2)+0.01, '$z$', 'Interpreter', 'latex', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left', 'FontSize', 16, 'Color', 'k');
    xlim([0 1]); ylim([0 1]);
    set(gca, 'XTick', [], 'YTick', [], 'XColor', 'k', 'YColor', 'k');
    covered = inpolygon(z(1), z(2), subset(K, 1), subset(K, 2));
    if covered
        fprintf('z is inside the convex hull at step %d.\n', k);
        break;
    end
end
if ~covered
    fprintf('No convex hull containing z was found.\n');
end