function measureInstalledFldScale(installedRoot, inputRoot, reportPath)
% The launcher verifies the fixed input files and computes the CPU oracle.
root = string(installedRoot);
assert(startsWith(string(which('radia.gpu.cuboidField')), root + filesep, IgnoreCase=true));
assert(startsWith(string(which('radia_mex')), root + filesep, IgnoreCase=true));
device = gpuDevice();
assert(strcmp(device.Name, "NVIDIA A100-SXM4-40GB"));
rows = cell(1, 4);
counts = [1000 10000 100000 1000000];
for k = 1:numel(counts)
    n = counts(k);
    boxes = readmatrix(fullfile(inputRoot, "boxes-" + n + ".csv"));
    points = readBinary(fullfile(inputRoot, "points-" + n + ".bin"), 'double', 3);
    indices = readBinary(fullfile(inputRoot, "indices-" + n + ".bin"), 'int32', 1);
    reference = readBinary(fullfile(inputRoot, "cpu-" + n + ".bin"), 'double', 3);
    assert(size(points, 1) == n);
    assert(size(reference, 1) == numel(indices));
    times = zeros(1, 4);
    for j = 1:numel(times)
        start = tic;
        [field, info] = radia.gpu.cuboidField(boxes, "b", points, Backend="gpu");
        times(j) = toc(start);
    end
    relativeL2 = norm(field(indices,:) - reference, 'fro') / norm(reference, 'fro');
    rows{k} = struct('targets', n, 'boxes', size(boxes, 1), ...
        'comparison_points', numel(indices), 'relative_l2', relativeL2, ...
        'order', info.order, 'separation', info.separation, 'leaf_capacity', info.leaf_capacity, ...
        'far_pairs', info.far_pairs, 'near_pairs', info.near_pairs, ...
        'cuda_cold_s', times(1), 'cuda_warm_median_s', median(times(2:end)));
end
[fid, message] = fopen(reportPath, 'w', 'n', 'UTF-8');
assert(fid >= 0, '%s', message);
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', jsonencode(struct('device', device.Name, 'rows', [rows{:}])));
end

function values = readBinary(path, type, columns)
[fid, message] = fopen(path, 'r', 'ieee-le');
assert(fid >= 0, '%s', message);
cleanup = onCleanup(@() fclose(fid));
values = fread(fid, [columns, inf], type)';
end
