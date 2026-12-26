function residual = checkTSA112(folder)
    % CHECKTSA112 Compare a translated four-way junction to direct PEC integration.
    % Use the folder returned by TSA112(false,true) or a complete run.
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    old = path;
    restore = onCleanup(@() path(old));
    addpath(fullfile(root, 'bin'), fullfile(root, 'src', 'matlab'));
    flush = onCleanup(@() tsa112Matrix());
    load(fullfile(folder, 'setup.mat'), 'Const', 'audit');
    Const.ProjectPath = folder;
    d = load(fullfile(folder, 'EM_Output', 'MeshOfEntireStructure.mat'), 'Mesh', 'Geom');
    edges = d.Mesh.RWG;
    owners = audit.owner(edges(:, 5:6));
    connected = owners(:, 1) ~= owners(:, 2);
    xy = d.Mesh.rCommonEdge(:, 1:2);
    p = find(audit.junctions(:, 3) == 4);
    ids = cell(2, 1);
    for j = 1:2
        site = audit.junctions(p(j), 1:2);
        ids{j} = find(connected & all(xy == site, 2));
        assert(numel(ids{j}) == 3 * audit.levels);
    end
    nodes = [d.Geom.x d.Geom.y d.Geom.z];
    geometry = pecSupport(nodes, d.Mesh.tri, edges);
    residual = zeros(2, 1);
    for j = 1:2
        u = ids{j};
        v = flipud(u);
        cached = tsa112Matrix(Const, u, v);
        direct = pecTile(geometry(u, :), geometry(v, :), Const.k, Const.Omega * Const.Mu / Const.k, false, reciprocalQuadrature());
        residual(j) = norm(cached - direct, 'fro') / norm(direct, 'fro');
    end
    fprintf('Junction residuals %.4g and %.4g\n', residual);
    assert(max(residual) < 1e-8, 'Translated junction failed the direct comparison.');
end
