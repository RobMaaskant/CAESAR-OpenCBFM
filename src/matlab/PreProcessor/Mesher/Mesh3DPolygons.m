function [Tri, nodes] = Mesh3DPolygons(polygons, nodes, rotations)
    % MESH3DPOLYGONS Triangulate each polygon in its local plane.
    % Keep the actual input row numbers when an edge vertex is unused.
    parts = cell(max(nodes(:, 4)), 1);
    for k = 1:numel(parts)
        ids = find(nodes(:, 4) == k);
        points = nodes(ids, 1:3);
        corners = polygons(polygons(:, 4) == k, 1:3);
        R = rotations(:, :, k);
        uv = (points - points(1, :)) * R.';
        boundary = (corners - points(1, :)) * R.';
        faces = Mesh2DPolygon(boundary, uv(:, 1), uv(:, 2));
        parts{k} = reshape(ids(faces), size(faces));
    end
    [nodes, Tri] = TriRWGRenumberingForTouchingMeshes(nodes, vertcat(parts{:}));
end
