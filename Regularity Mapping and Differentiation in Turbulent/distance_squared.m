function dist2 = distance_squared(x, y)
% Squared Euclidean distance between two sets of points.

dist2 = zeros(size(x, 1), size(y, 1));
for d = 1:size(x, 2)
    dist2 = dist2 + (x(:, d) - y(:, d)').^2;
end
end
