function result = compare_planar(folder)
    % COMPARE_PLANAR Compare a small design_array run with unreduced EFIE.
    %   The mesh, feed signs, ground and kernel are shared. No ACA or CBFs.
    root = fileparts(mfilename('fullpath'));
    oldPath = path;
    mode = getenv('OPENCBFM_MATRIX_STORAGE');
    previous = pwd;
    cleanup = onCleanup(@() restore(previous, oldPath, mode));
    addpath(fullfile(root, 'bin'), genpath(fullfile(root, 'src', 'matlab')));
    setenv('OPENCBFM_MATRIX_STORAGE', 'ram');
    d = load(fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat'), ...
             'Const', 'Geom', 'Mesh', 'Zant');
    g = d.Geom;
    mesh = d.Mesh;
    ports = double(g.RWGPortIndex(:));
    stride = 1 + (numel(ports) > 1 && isequal(g.Ports(1, 1:2), g.Ports(2, 1:2)));
    positions = g.Ports(1:stride:end, :);
    sites = size(positions, 1);
    count = size(mesh.RWG, 1);
    perSite = count / sites;
    assert(mod(perSite, 1) == 0 && numel(ports) == stride * sites && d.Const.InfGndPlane);
    assert(sites <= 12, 'Dense check limited to 12 sites. Validate a smaller subset.');
    ids = @(i) (i - 1) * perSite + (1:perSite);
    xyz = [g.x g.y g.z];
    ref = mesh.RWG(ids(1), 1:4);
    for i = 1:sites
        local = mesh.RWG(ids(i), 1:4);
        offset = positions(i, :) - positions(1, :);
        assert(max(abs(xyz(local(:), :) - xyz(ref(:), :) - offset), [], 'all') < 1e-10);
    end

    % Translated pairs with identical signed offsets share the same dense block.
    [row, col] = ndgrid(1:sites);
    shifts = positions(col(:), :) - positions(row(:), :);
    [~, ~, group] = unique(round(shifts, 10), 'rows');
    A = complex(zeros(count));
    d.Const.RadiationEfficiency = false;
    mesh.Zs = zeros(size(mesh.tri, 1), 1);
    for k = 1:max(group)
        pair = find(group == k);
        r = row(pair(1));
        c = col(pair(1));
        block = BuildImpedanceMatrixBlock(d.Const, g, mesh, ids(c).', ids(r).', ...
                                          1, [], zeros(0, 3), 0);
        for j = pair.'
            A(ids(row(j)), ids(col(j))) = block;
        end
        fprintf('Direct block %d of %d\n', k, max(group));
    end
    lengths = reshape(mesh.l(ports), [], 1);
    V = sparse(ports, (1:numel(ports)).', -lengths, count, numel(ports));
    I = A \ full(V);
    result.Zfull = (lengths .* I(ports, :)) \ eye(numel(ports));
    result.error = norm(d.Zant - result.Zfull, 'fro') / norm(result.Zfull, 'fro');
    result.maxOhm = max(abs(d.Zant - result.Zfull), [], 'all');
    assert(isfinite(result.error));
    fprintf('Direct MoM difference %.6g %%, maximum %.6g ohm\n', ...
            100 * result.error, result.maxOhm);
end

function restore(previous, oldPath, mode)
    cd(previous);
    path(oldPath);
    setenv('OPENCBFM_MATRIX_STORAGE', mode);
end
