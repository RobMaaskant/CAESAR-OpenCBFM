function tri = Mesh2DPolygon(Vertices, x, y)

    % ==== Mesh 2D Polygon
    tri = delaunay(x, y);
    % Reject zero-area slivers on collinear polygon edges before RWG assembly.
    dx = reshape(x(tri(:, 2:3)), [], 2) - x(tri(:, 1));
    dy = reshape(y(tri(:, 2:3)), [], 2) - y(tri(:, 1));
    area2 = abs(dx(:, 1) .* dy(:, 2) - dx(:, 2) .* dy(:, 1));
    scale = max(max(x) - min(x), max(y) - min(y));
    tri = tri(area2 > 64 * eps(scale^2), :);

    % ==== Delete Triangles Outside Polygon ====
    rc = ([x(tri(:, 1)) y(tri(:, 1))] + [x(tri(:, 2)) y(tri(:, 2))] + ...
          [x(tri(:, 3)) y(tri(:, 3))]) / 3;
    [IN ON] = inpolygon(rc(:, 1), rc(:, 2), Vertices(:, 1), Vertices(:, 2));
    IndexInside = find((IN .* (~ON)) == 1);
    tri = tri(IndexInside, :);

    return
