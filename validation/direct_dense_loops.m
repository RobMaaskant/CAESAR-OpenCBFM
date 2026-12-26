function [Z, residual] = direct_dense_loops(folder)
    % DIRECT_DENSE_LOOPS Unreduced reference for the 17 by 17 loop regression.
    % Requires a fresh denseLoops run, compiled pecTile and substantial RAM.
    root = fileparts(fileparts(mfilename('fullpath')));
    old = path;
    cleanup = onCleanup(@() path(old));
    addpath(fullfile(root, 'bin'), genpath(fullfile(root, 'src', 'matlab')));
    d = load(fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat'), 'Geom', 'Mesh', 'Const');
    g = d.Geom;
    m = d.Mesh;
    assert(d.Const.InfGndPlane && d.Const.Freq(1) == 150e6 && d.Const.ReciprocalQuadrature);
    [ix, iy] = meshgrid(-8:8);
    assert(max(abs(g.Ports - [.80 * [ix(:) iy(:)], .50 * ones(289, 1)]), [], 'all') < 1e-10);
    rows = pecSupport([g.x g.y g.z], uint32(m.tri), uint32(m.RWG));
    assert(isequal(size(rows), [16184 25]));
    assert(isequal(double(g.RWGPortIndex(:)), (2:56:16184).'));
    local = rows(1:56, :);
    for site = 1:289
        translated = rows((site - 1) * 56 + (1:56), :);
        translated(:, 1:3:24) = translated(:, 1:3:24) - .8 * (ix(site) + 8);
        translated(:, 2:3:24) = translated(:, 2:3:24) - .8 * (iy(site) + 8);
        assert(max(abs(translated - local), [], 'all') < 1e-10);
    end

    % All 33-by-33 signed offsets. No CBFs or cross approximation.
    [dx, dy] = meshgrid(-16:16);
    source = repmat(local, 1089, 1);
    source(:, 1:3:24) = source(:, 1:3:24) + repelem(.8 * dx(:), 56);
    source(:, 2:3:24) = source(:, 2:3:24) + repelem(.8 * dy(:), 56);
    blocks = reshape(pecTile(local, source, pi, 120 * pi, true, true), 56, 56, []);
    blocks = (blocks + permute(blocks(:, :, end:-1:1), [2 1 3])) / 2;
    shift = ix(:) * 33 + iy(:);
    group = 545 + shift.' - shift;
    if ispc
        [~, systemInfo] = memory;
        assert(systemInfo.PhysicalMemory.Available > 12e9, 'Free at least 12 GB before this solve.');
    end
    A = complex(zeros(16184));
    for site = 1:289
        A((site - 1) * 56 + (1:56), :) = reshape(blocks(:, :, group(site, :)), 56, []);
    end
    rhs = sparse(2:56:16184, 1:289, -m.l(2), 16184, 289);
    currents = A \ full(rhs);
    residual = norm(A * currents - rhs, 'fro') / norm(rhs, 'fro');
    Z = (-rhs.' * currents) \ eye(289);
end
