function mapped = tsa112Map(ids, offset, mesh, nodes)
    % TSA112MAP Preserve branch identity at multi-sheet junctions.
    % Match both signed, ordered triangles and their free vertices on the
    % same picometre grid used when building the mesh. No sorting by edge alone.
    rwg = mesh.RWG;
    vertices = [mesh.tri(rwg(:, 5), :) rwg(:, 1) mesh.tri(rwg(:, 6), :) rwg(:, 3)];
    base = nodes(vertices(ids, 1), :) + offset;
    inBox = all(nodes(vertices(:, 1), :) >= min(base, [], 1) - 1e-11 & ...
                nodes(vertices(:, 1), :) <= max(base, [], 1) + 1e-11, 2);
    candidates = find(inBox);
    ref = zeros(numel(ids), 24);
    pool = zeros(numel(candidates), 24);
    for j = 1:8
        xyz = 3 * (j - 1) + (1:3);
        ref(:, xyz) = nodes(vertices(ids, j), :) + offset;
        pool(:, xyz) = nodes(vertices(candidates, j), :);
    end
    ref = round(ref * 1e12);
    pool = round(pool * 1e12);
    [found, location] = ismember(ref, pool, 'rows');
    assert(all(found) && numel(unique(location)) == numel(ids), 'Missing or duplicate translated RWG.');
    assert(size(unique(pool, 'rows'), 1) == size(pool, 1), 'Ambiguous target geometry.');
    mapped = candidates(location);
end
