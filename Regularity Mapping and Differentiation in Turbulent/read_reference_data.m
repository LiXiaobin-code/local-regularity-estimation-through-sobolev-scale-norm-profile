function [points, dx, dy] = read_reference_data(filename, n)
% Read the first n rows in the form [x, y, dx, dy].

fid = fopen(filename, 'r');
assert(fid >= 0, 'Cannot open %s.', filename);
file_cleanup = onCleanup(@() fclose(fid));

data = textscan(fid, '%f%f%f%f', n, ...
    'Delimiter', {' ', '\t'}, 'MultipleDelimsAsOne', true, ...
    'CollectOutput', true);
data = data{1};

assert(size(data, 1) == n, 'The reference file has the wrong number of rows.');
points = data(:, 1:2);
dx = data(:, 3);
dy = data(:, 4);
end
