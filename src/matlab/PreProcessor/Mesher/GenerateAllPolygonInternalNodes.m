function InternalNodes3D = GenerateAllPolygonInternalNodes(Polygons, CellSize, RotationMatrices)

    NoOfPolygons = Polygons(end, end);
    InternalNodes3D = [];
    for n = 1:NoOfPolygons
        RotationMatrix = RotationMatrices(:, :, n);
        PolygonIndex = find(Polygons(:, 4) == n);
        NoOfPolygonVertices3D = size(PolygonIndex, 1);
        PolygonVertices3D = Polygons(PolygonIndex, 1:3);
        r1 = PolygonVertices3D(1, :);
        Vertices2D = [];
        for m = 1:NoOfPolygonVertices3D
            Vertices2D(m, :) = (RotationMatrix * (PolygonVertices3D(m, :) - r1).').';
        end
        if size(CellSize, 1) > 1
            InternalVertices2D = GenerateInternalNodes(Vertices2D, CellSize(n));
        else
            InternalVertices2D = GenerateInternalNodes(Vertices2D, CellSize);
        end
        NoOfVertices2D = size(InternalVertices2D, 1);
        InternalVertices3D = [];
        for m = 1:NoOfVertices2D
            InternalVertices3D(m, :) = (inv(RotationMatrices(:, :, n)) * InternalVertices2D(m, :).' + ...
                                        r1.').';
        end
        InternalNodes3D = [InternalNodes3D; InternalVertices3D n * ones(size(InternalVertices3D, 1), 1)];
    end

    return
