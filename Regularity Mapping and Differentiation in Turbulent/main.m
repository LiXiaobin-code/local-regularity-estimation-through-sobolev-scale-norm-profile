clear;
clc;
close all;

project_folder = fileparts(mfilename('fullpath'));
addpath(project_folder);

output_folder = fullfile(project_folder, 'figure_ordered');
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end

% Main parameters
knn_number = 20;
m1 = 5.0;
m2 = 5.1;
iqr_factor = 1.5;
care_k = [5, 9, 16];
regularity_plot_care = 1;
derivative_care = 2;
rbf_scale = 6;
rbf_order = 3;

%% Solution field and native norm

load(fullfile(project_folder, 'Data.mat'), 'p', 'rhs', 't');
load(fullfile(project_folder, 'RKHS.mat'), ...
    'native_norm0', 'native_norm1', 'native_norm2');

dsites = double(p);
epoints = dsites;
fvalues = double(rhs(:));
nsites = size(dsites, 1);

tree = KDTreeSearcher(dsites);
[neighbor_idx, ~] = knnsearch(tree, epoints, 'K', knn_number);

native_norm0 = real(native_norm0(:));
native_norm1 = real(native_norm1(:));
native_norm2 = real(native_norm2(:));

norm_values = [native_norm1, native_norm2] ./ native_norm0;
log_norm = log10(norm_values);
slope = (log_norm(:, 2) - log_norm(:, 1)) / (m2 - m1);
regularity = -(log_norm(:, 1) - slope * m1) ./ slope;

q1 = quantile(native_norm1, 0.25);
q3 = quantile(native_norm1, 0.75);
upper_bound = q3 + iqr_factor * (q3 - q1);
smooth_idx = native_norm1 <= upper_bound;
regularity(smooth_idx) = m1;
outlier_idx = find(~smooth_idx);

plot_field(dsites, fvalues, ...
    fullfile(output_folder, '01_pde_solution.png'), [], 24:2:36, {});

norm_ticks = arrayfun(@(k) sprintf('10^{%d}', k), 1:5, ...
    'UniformOutput', false);
plot_field(dsites, log10(native_norm1), ...
    fullfile(output_folder, '02_native_norm.png'), [], 1:5, norm_ticks);

fprintf('Nodes: %d, outliers: %d\n', nsites, numel(outlier_idx));

%% Stencil shift and flagged points

outliers = epoints(outlier_idx, :);
row_id = repmat((1:nsites)', 1, knn_number);
membership = sparse(row_id(:), neighbor_idx(:), true, nsites, nsites);

updated_regularity = cell(3, 1);
updated_labels = cell(3, 1);
shifted_rows = cell(3, 1);

for care = 1:3
    k = care_k(care);
    required_nodes = knnsearch(tree, outliers, 'K', k);
    best_rows = zeros(numel(outlier_idx), 1);
    shifted_values = zeros(numel(outlier_idx), 1);

    for i = 1:numel(outlier_idx)
        candidates = find(membership(:, required_nodes(i, 1)));
        for j = 2:k
            rows_j = find(membership(:, required_nodes(i, j)));
            candidates = intersect(candidates, rows_j, 'stable');
        end

        if isempty(candidates)
            candidates = outlier_idx(i);
        end

        [shifted_values(i), best] = max(regularity(candidates));
        best_rows(i) = candidates(best);
    end

    values = regularity;
    values(outlier_idx) = shifted_values;
    updated_regularity{care} = values;
    updated_labels{care} = make_labels(values);
    shifted_rows{care} = best_rows;
end

plot_field(dsites, updated_regularity{regularity_plot_care}, ...
    fullfile(output_folder, '03_shifted_regularity.png'), [0, 5], 0:5, {});

idx_alpha2 = updated_labels{3} < 3;
idx_alpha1 = updated_labels{2} < 2;
idx_alpha0 = updated_labels{1} < 1;

plot_points(epoints(idx_alpha2, :), ...
    fullfile(output_folder, '04_flagged_alpha2.png'));
plot_points(epoints(idx_alpha1, :), ...
    fullfile(output_folder, '05_flagged_alpha1.png'));
plot_points(epoints(idx_alpha0, :), ...
    fullfile(output_folder, '06_flagged_alpha0.png'));

flagged_counts = [nnz(idx_alpha2), nnz(idx_alpha1), nnz(idx_alpha0)];
fprintf('Flagged points: %d, %d, %d\n', flagged_counts);

%% Derivative comparison

reference_file = fullfile(project_folder, 'data.txt');
[reference_sites, exact_dx, exact_dy] = read_reference_data(reference_file, nsites);

point_error = max(abs(reference_sites - dsites), [], 'all');
assert(point_error < 1e-10, 'The point order in data.txt does not match Data.mat.');

cache_file = fullfile(output_folder, 'rbf_cache.mat');
if isfile(cache_file)
    load(cache_file, 'pf', 'pf_shifted');
else
    pf = rbf_derivative(epoints, dsites, fvalues, neighbor_idx, ...
        rbf_order, rbf_scale);

    rows = shifted_rows{derivative_care};
    shifted_stencils = neighbor_idx(rows, :);
    pf_shifted = rbf_derivative(outliers, dsites, fvalues, ...
        shifted_stencils, rbf_order, rbf_scale);

    save(cache_file, 'pf', 'pf_shifted', '-v7.3');
end

pf_corrected = pf;
pf_corrected(outlier_idx, :) = pf_shifted;
approx_dx = pf_corrected(:, 2);

plot_derivative(reference_sites, exact_dx, ...
    fullfile(output_folder, '07_fem_reference_dx.png'), 105);
plot_derivative(reference_sites, approx_dx, ...
    fullfile(output_folder, '08_rbf_fd_dx.png'), 105);

hybrid_dx = approx_dx;
fallback_idx = updated_labels{derivative_care} < 2;
hybrid_dx(fallback_idx) = exact_dx(fallback_idx);

relative_error = abs(hybrid_dx - exact_dx) / max(abs(exact_dx));
plot_error(reference_sites, relative_error, ...
    fullfile(output_folder, '09_relative_absolute_error.png'), [-5, 0]);

save(fullfile(output_folder, 'results.mat'), 'exact_dx', 'exact_dy', ...
    'approx_dx', 'hybrid_dx', 'relative_error', 'fallback_idx', ...
    'flagged_counts', '-v7.3');

fprintf('FEM fallback points: %d\n', nnz(fallback_idx));
fprintf('All figures are saved in:\n%s\n', output_folder);

function labels = make_labels(values)
labels = 5 * ones(size(values));
labels(values < 1.5) = 0;
labels(values >= 1.5 & values < 2.5) = 1;
labels(values >= 2.5 & values < 3.5) = 2;
labels(values >= 3.5 & values < 4.5) = 3;
labels(values >= 4.5) = 4;
end
