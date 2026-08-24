clc; clear; close all;
warning off;

V = [0.44 0.60; 0.70 0.68; 0.34 0.27];
z = [0.5 0.5];
plot_vertex_arrows(V, z, 0.65);
plot_edge_circles(V, z, 0.4, 0.6);
plot_vertex_circles(V, z, 0.4, 0.6);


% plot_vertex_arrows(V, z, 0.65, outputFolder);
% plot_edge_circles(V, z, 0.4, 0.6, outputFolder);
% plot_vertex_circles(V, z, 0.4, 0.6, outputFolder);

function plot_vertex_arrows(V, z, arrowLength)
    fig = figure('Color','w'); hold on; axis equal;
    draw_frame([0 0 1 1]); plot_triangle(V); plot_query_point(z);
    for i = 1:3
        d = unit_vector(z - V(i,:));
        quiver(V(i,1), V(i,2), arrowLength*d(1), arrowLength*d(2), 0, ...
            'LineWidth',2, 'MaxHeadSize',0.2, 'Color',[1 0.5 0], 'AutoScale','off');
    end
    xlim([0 1]); ylim([0 1]); axis off;
    % save_png_nocrop(fig, fullfile(pwd,'arrow_all.png'), 400);
end

function plot_edge_circles(V, z, offset, radius)
    centers = edge_circle_centers(V, z, offset);
    fig = figure('Color','w'); hold on; axis equal;
    draw_frame([-0.5 -0.5 2 2]); plot_circle_overlaps(centers, radius);
    plot_triangle(V); plot_query_point(z);
    for i = 1:3
        draw_circle(centers(i,:), radius, [0.3 0.6 1]);
    end
    axis off;
    % save_png_nocrop(fig, fullfile(pwd,'edge_circles.png'), 400);
end

function plot_vertex_circles(V, z, offset, radius)
    directions = zeros(3,2);
    for i = 1:3
        directions(i,:) = unit_vector(z - V(i,:));
    end
    centers = V + offset*directions;
    fig = figure('Color','w'); hold on; axis equal;
    plot_circle_overlaps(centers, radius); draw_frame([-0.5 -0.5 2 2]);
    plot_triangle(V); plot_query_point(z);
    for i = 1:3
        draw_circle(centers(i,:), radius, [1 0.5 0]);
    end
    axis off;
    % save_png_nocrop(fig, fullfile(pwd,'vertex_circles.png'), 400);
end

function centers = edge_circle_centers(V, z, offset)
    centers = zeros(3,2);
    for i = 1:3
        j = mod(i,3) + 1;
        midpoint = 0.5*(V(i,:) + V(j,:));
        edgeDir = unit_vector(V(j,:) - V(i,:));
        normalDir = [edgeDir(2), -edgeDir(1)];
        if dot(z - midpoint, normalDir) < 0
            normalDir = -normalDir;
        end
        centers(i,:) = midpoint + offset*normalDir;
    end
end

function plot_circle_overlaps(centers, radius)
    theta = linspace(0, 2*pi, 600);
    circles = cell(3,1);
    for i = 1:3
        P = [centers(i,1) + radius*cos(theta); centers(i,2) + radius*sin(theta)].';
        circles{i} = polyshape(P(:,1), P(:,2));
    end
    inter12 = intersect(circles{1}, circles{2});
    inter23 = intersect(circles{2}, circles{3});
    inter31 = intersect(circles{3}, circles{1});
    inter123 = intersect(inter12, circles{3});
    plot(inter123, 'FaceColor',[1 0.7 0.7], 'FaceAlpha',1, 'EdgeColor','none');
    plot(subtract(inter12,inter123), 'FaceColor',[1 1 0.7], 'FaceAlpha',0.45, 'EdgeColor','none');
    plot(subtract(inter23,inter123), 'FaceColor',[1 1 0.7], 'FaceAlpha',0.45, 'EdgeColor','none');
    plot(subtract(inter31,inter123), 'FaceColor',[1 1 0.7], 'FaceAlpha',0.45, 'EdgeColor','none');
end

function plot_triangle(V)
    plot([V(:,1); V(1,1)], [V(:,2); V(1,2)], 'k-', 'LineWidth',1.2);
    plot(V(:,1), V(:,2), 'ko', 'MarkerFaceColor','k');
end

function plot_query_point(z)
    plot(z(1), z(2), 'yp', 'MarkerEdgeColor','w', 'MarkerFaceColor','r', 'MarkerSize',14);
    text(z(1)+0.01, z(2)+0.01, '$z$', 'Interpreter','latex', ...
        'VerticalAlignment','bottom', 'HorizontalAlignment','left', 'FontSize',16, 'Color','k');
end

function draw_frame(position)
    rectangle('Position',position, 'EdgeColor',[0.3 0.3 0.3], 'LineWidth',1);
end

function draw_circle(center, radius, color)
    theta = linspace(0, 2*pi, 720);
    plot(center(1) + radius*cos(theta), center(2) + radius*sin(theta), 'Color',color, 'LineWidth',2.2);
end

function u = unit_vector(v)
    nv = norm(v);
    if nv == 0
        u = v;
    else
        u = v / nv;
    end
end

function save_png_nocrop(fig, filename, resolution)
    set(fig, 'Color','w', 'InvertHardcopy','off');
    exportgraphics(fig, filename, 'Resolution',resolution, 'BackgroundColor','white', 'ContentType','image');
end