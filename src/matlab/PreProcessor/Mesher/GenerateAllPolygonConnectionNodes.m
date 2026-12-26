function CommonNodes3D = ...
    GenerateAllPolygonConnectionNodes(Polygons, BoundaryNodes3D, RotationMatrices)

    NoOfPolygons = Polygons(end, end);
    CommonNodes3D = [];
    for m = 1:NoOfPolygons
        for n = 1:NoOfPolygons
            if m ~= n
                PolygonIndex = find(Polygons(:, 4) == m);
                BoundaryNodesIndex = find(BoundaryNodes3D(:, 4) == n);
                BN = BoundaryNodes3D(BoundaryNodesIndex, 1:3);
                NoOfBoundaryNodes = size(BN, 1);
                RotationMatrix = RotationMatrices(:, :, m);
                Vertices3D = Polygons(PolygonIndex, 1:3);
                r1 = Vertices3D(1, :);
                NoOfVertices3D = size(Vertices3D, 1);
                Vertices2D = zeros(size(Vertices3D));
                for mm = 1:NoOfVertices3D % Transform Polygon Under Test to XY-Plane
                    Vertices2D(mm, :) = (RotationMatrix * (Vertices3D(mm, :) - r1).').';
                end
                BN2D = zeros(size(BN));
                for mm = 1:NoOfBoundaryNodes % Transform Boundary Nodes Under Test to XY-Plane
                    BN2D(mm, :) = (RotationMatrix * (BN(mm, :) - r1).').';
                end
                x = [BN2D(find(abs(BN2D(:, 3)) < 1e-10), 1)];
                y = [BN2D(find(abs(BN2D(:, 3)) < 1e-10), 2)];
                if (size(x, 1) > 2) & (size(y, 1) > 2)
                    Vec = VectorProduct([0 0 1], [x(2) - x(1) y(2) - y(1) 0]);
                    Vec = [Vec(1) * 0.789123 Vec(2) * 0.432198 0];
                    Normal = Vec ./ norm(Vec, 2);
                    IN1 = inpolygon(x, y, Vertices2D(:, 1) + 1E-10 * Normal(:, 1), Vertices2D(:, 2) + ...
                                    1E-10 * Normal(:, 2));
                    IN2 = inpolygon(x, y, Vertices2D(:, 1) - 1E-10 * Normal(:, 1), Vertices2D(:, 2) - ...
                                    1E-10 * Normal(:, 2));
                    IN3 = inpolygon(x, y, Vertices2D(:, 1), Vertices2D(:, 2));
                    IN = IN1 | IN2 | IN3;
                else
                    IN = inpolygon(x, y, Vertices2D(:, 1), Vertices2D(:, 2));
                end
                Vertices2D = [x(find(IN)) y(find(IN)) zeros(size(find(IN), 1), 1)];
                [NoOfVertices2D, Pos] = size(Vertices2D);
                if NoOfVertices2D ~= 0
                    Vertices3D = [];
                    for mm = 1:NoOfVertices2D
                        Vertices3D(mm, :) = (inv(RotationMatrix) * Vertices2D(mm, :).' + r1.').';
                    end
                    CommonNodes3D = [CommonNodes3D; Vertices3D m * ones(size(Vertices3D, 1), 1)];
                end
            end
        end
    end

    return
