function InternalNodes = GenerateInternalNodes(Vertices, CellSize)

    % ==== Creating Internal Nodes ====
    PolygonMaxX = max(Vertices(:, 1));
    PolygonMinX = min(Vertices(:, 1));
    PolygonMaxY = max(Vertices(:, 2));
    PolygonMinY = min(Vertices(:, 2));

    [X, Y] = ndgrid(PolygonMinX:CellSize:PolygonMaxX, ...
                    PolygonMinY:CellSize:PolygonMaxY);

    x = reshape(X, size(X, 1) * size(X, 2), 1);
    y = reshape(Y, size(Y, 1) * size(Y, 2), 1);
    z = zeros(size(X, 1) * size(X, 2), 1);

    [IN ON] = inpolygon(x, y, Vertices(:, 1), Vertices(:, 2));
    IndexInside = find((IN .* (~ON)) == 1);
    x = x(IndexInside);
    y = y(IndexInside);
    z = zeros(size(x, 1), 1);
    InternalNodes = [x y z];

    if ~isempty(InternalNodes)
        IN1 = inpolygon(InternalNodes(:, 1) + 1e-10, InternalNodes(:, 2) + 1e-10, ...
                        Vertices(:, 1), Vertices(:, 2));
        IN2 = inpolygon(InternalNodes(:, 1) - 1e-10, InternalNodes(:, 2) - 1e-10, ...
                        Vertices(:, 1), Vertices(:, 2));
        InternalNodes(find(IN1 ~= IN2), :) = [];
    end

    return
