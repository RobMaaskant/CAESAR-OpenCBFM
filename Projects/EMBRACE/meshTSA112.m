function [Mesh, Geom, CBFM, audit] = meshTSA112(CBFM, Const)
    % Conforming mesh. Each fin runs along a diagonal of its ground square.
    % Order the elements along x first, then y. Rotate the second family by 90 degrees.
    pitch = 0.125;
    [ix, iy] = ndgrid(0:7, 0:6);
    pos = pitch * [ix(:) + 0.5 iy(:) + 1; ix(:) + 1 iy(:) + 0.5];
    pos(:, 3) = 0;
    [nodes, tri, port] = unitTSA(pitch);
    diamond = pitch / 2 * [1 0 0; 0 1 0; -1 0 0; 0 -1 0];
    points = cell(112, 1); triangles = cell(112, 1);
    for pol = 1:2
        if pol == 2, nodes = [-nodes(:, 2) nodes(:, 1) nodes(:, 3)]; end
        members = (1:56) + 56 * (pol - 1);
        % Only polygon vertices are needed for neighbourhood classification.
        CBFM.Block(pol).Polygons = [diamond ones(4, 1)];
        CBFM.Block(pol).BlockArrayPositions = pos(members, :);
        CBFM.Block(pol).Ports = port;
        CBFM.Block(pol).ResolutionBoundaryNodes = pitch / 6;
        CBFM.Block(pol).CellSize = pitch / 6;
        for k = members
            points{k} = nodes + pos(k, :);
            triangles{k} = tri + size(nodes, 1) * (k - 1);
        end
    end
    [xyz, ~, map] = unique(round(vertcat(points{:}) * 1e12) / 1e12, 'rows');
    T = map(vertcat(triangles{:}));
    owner = repelem((1:112)', size(tri, 1));
    assert(size(unique(sort(T, 2), 'rows'), 1) == size(T, 1), 'Duplicate triangle.');
    Mesh.tri = T;
    Mesh.r1 = xyz(T(:, 1), :); Mesh.r2 = xyz(T(:, 2), :); Mesh.r3 = xyz(T(:, 3), :);
    Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
    [Mesh.A, Mesh.Normal] = AreaNormalTriangle(Mesh.r1, Mesh.r2, Mesh.r3);
    assert(min(Mesh.A) > 1e-14);
    Mesh.GNDtriIndex = [];
    Mesh.CellSize = repmat(pitch / 6, 112, 1);
    Geom.x = xyz(:, 1); Geom.y = xyz(:, 2); Geom.z = xyz(:, 3);
    Geom.Ports = pos + port;
    Geom.ResolutionBoundaryNodes = Mesh.CellSize;
    Geom.Polygons = [repmat(diamond, 112, 1) + repelem(pos, 4, 1) repelem((1:112)', 4)];
    % For k sheets sharing a segment, connect adjacent faces in a chain.
    % Its incidence matrix has rank k-1. Six pairwise RWGs at a four-way
    % junction would be dependent. Face order is translation invariant.
    edges = [T(:, [2 3 1]); T(:, [3 1 2]); T(:, [1 2 3])];
    edges = [sort(edges(:, 1:2), 2), repmat((1:size(T, 1))', 3, 1), edges(:, 3)];
    edges = sortrows(edges, [1 2 3]);
    hit = all(diff(edges(:, 1:2)) == 0, 2);
    a = find(hit); b = a + 1;
    M = [edges(a, 4), edges(a, 1), edges(b, 4), edges(a, 2), edges(a, 3), edges(b, 3)];
    Mesh.RWG = M;
    Mesh.l = vecnorm(xyz(M(:, 2), :) - xyz(M(:, 4), :), 2, 2);
    Mesh.rCommonEdge = (xyz(M(:, 2), :) + xyz(M(:, 4), :)) / 2;
    [Mesh, Geom] = DefinePortPolarityUniquely(Mesh, Geom);
    idx = Geom.RWGPortIndex;
    assert(numel(unique(idx)) == 112 && max(vecnorm(Mesh.rCommonEdge(idx, :) - Geom.Ports, 2, 2)) < 1e-10);
    assert(all(owner(M(idx, 5)) == (1:112)') && all(owner(M(idx, 6)) == (1:112)'));
    axis = xyz(Mesh.RWG(idx, 3), :) - xyz(Mesh.RWG(idx, 1), :);
    assert(all(axis(1:56, 1) > 0) && all(axis(57:112, 2) > 0));
    n = diff([find([true; ~hit]); size(edges, 1) + 1]);
    assert(max(n) == 4 && size(M, 1) == sum(n - 1));
    links = owner(M(:, 5)) ~= owner(M(:, 6));
    xy = Mesh.rCommonEdge(:, 1:2);
    vertical = links & abs(xyz(M(:, 2), 3) - xyz(M(:, 4), 3)) > 1e-10;
    [sites, ~, sid] = unique(xy(vertical, :), 'rows');
    height = accumarray(sid, Mesh.l(vertical));
    arms = 1 + round(height / 0.300);
    assert(max(abs(height - 0.300 * (arms - 1))) < 1e-9);
    audit.crosses = nnz(arms == 4); audit.tees = nnz(arms == 3);
    audit.elbows = nnz(arms == 2); audit.junctions = [sites arms];
    assert(audit.crosses == 42 && audit.tees == 13 && audit.elbows == 1);
    % Check every vertical segment individually, including all four sheets.
    layers = unique(Mesh.rCommonEdge(vertical, 3));
    for k = 1:size(sites, 1)
        at = find(vertical & all(xy == sites(k, :), 2));
        [~, ~, row] = unique(Mesh.rCommonEdge(at, 3));
        assert(max(row) == length(layers) && all(accumarray(row, 1) == arms(k) - 1));
        assert(numel(unique(owner(M(at, 5:6)))) == arms(k));
    end
    audit.groundArea = sum(Mesh.A(abs(Mesh.rc(:, 3)) < 1e-12));
    assert(abs(audit.groundArea - 56 * pitch^2) < 1e-10);
    audit.owner = owner; audit.pos = pos; audit.port = Geom.Ports;
    audit.verticalLinks = nnz(vertical); audit.levels = numel(layers);
    audit.groundLinks = nnz(links & ~vertical);
    assert(all(xyz(M(links & ~vertical, 2), 3) == 0) && audit.groundLinks == 3 * 195);
    audit.rwgs = size(M, 1); audit.triangles = size(T, 1);
end

function [nodes, T, port] = unitTSA(pitch)
    % Reference dimensions in mm. The assumed straight slot and gap are explicit.
    W = 1000 * pitch; H = 300; D = 24; Lg = 13; Ls = 15; slot = 0.5;
    aperture = 105; rate = 0.025; fold = 1;
    centre = Lg + D + 8; gapHeight = 1.5;
    t = linspace(0, pi - asin(slot / D), 8)';
    z0 = Lg + D + Ls;
    z = [0; Lg / 2; Lg; Lg + D / 2 * (1 - cos(t(2:end))); centre - 4; ...
         centre - gapHeight / 2; centre + gapHeight / 2; z0; linspace(z0 + (H - z0) / 15, H, 15)'];
    half = [0; 0; 0; D / 2 * sin(t(2:end)); repmat(slot / 2, 4, 1); zeros(15, 1)];
    flare = z > z0;
    half(flare) = slot / 2 + (aperture - slot) / 2 * expm1(rate * (z(flare) - z0)) / expm1(rate * (H - z0));
    nodes = zeros(0, 3); T = zeros(0, 3);
    for side = [-1 1]
        for j = 1:numel(z) - 1
            q = [0 1 / 3 2 / 3 1];
            u = side * (half(j) + (W / 2 - half(j)) * q);
            v = side * (half(j + 1) + (W / 2 - half(j + 1)) * q);
            for h = 1:3
                quad([u(h) 0 z(j)], [u(h + 1) 0 z(j)], [v(h + 1) 0 z(j + 1)], [v(h) 0 z(j + 1)]);
            end
            if j >= 3
                quad([u(1) 0 z(j)], [v(1) 0 z(j + 1)], [v(1) fold z(j + 1)], [u(1) fold z(j)]);
            end
        end
    end
    % A rectangular gap port. Its diagonal RWG is centred on the slot.
    z1 = centre - gapHeight / 2; z2 = centre + gapHeight / 2;
    quad([-slot / 2 0 z1], [slot / 2 0 z1], [slot / 2 0 z2], [-slot / 2 0 z2]);
    port = [0 0 centre] / 1000;
    % Four triangular sectors. Three intervals on every shared boundary.
    for sx = [-1 1]
        for sy = [-1 1]
            u = [sx * W / 6 0 0]; v = [0 sy * W / 6 0];
            for j = 0:2
                for l = 0:2 - j
                    o = j * u + l * v;
                    face(o, o + u, o + v);
                    if j + l < 2, face(o + u, o + u + v, o + v); end
                end
            end
        end
    end
    [nodes, ~, map] = unique(round(nodes * 1e9) / 1e12, 'rows');
    T = map(T);

    function quad(a, b, c, d)
        face(a, b, c); face(a, c, d);
    end
    function face(a, b, c)
        T(end + 1, :) = size(nodes, 1) + (1:3);
        nodes(end + (1:3), :) = [a; b; c];
    end
end
