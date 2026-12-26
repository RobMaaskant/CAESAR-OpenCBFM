function Mesh = BuildListOfRWG(Const, Mesh, Geom)

    tri = Mesh.tri;
    rc = Mesh.rc;
    x = Geom.x;
    y = Geom.y;
    z = Geom.z;
    NumberOfRWG = 0;

    NumberOfTriangles = size(tri, 1);
    OriginalMatrix = [1 2 3; 1 2 3; 1 2 3]';
    RotationMatrix = [1 2 3; 2 3 1; 3 1 2]';

    for n = 1:NumberOfTriangles
        TriangleDiff = [tri(n, 1) - tri(n + 1:end, 1) tri(n, 2) - tri(n + 1:end, 2) ...
                        tri(n, 3) - tri(n + 1:end, 3) tri(n, 1) - tri(n + 1:end, 2) ...
                        tri(n, 2) - tri(n + 1:end, 3) tri(n, 3) - tri(n + 1:end, 1) ...
                        tri(n, 1) - tri(n + 1:end, 3) tri(n, 2) - tri(n + 1:end, 1) ...
                        tri(n, 3) - tri(n + 1:end, 2)];
        ZeroLocations = (TriangleDiff == 0);
        NumberOfZeros = sum(ZeroLocations, 2);
        NeighbouringTriangle = find(NumberOfZeros == 2) + n;
        NumberOfNeighbouringTriangles = size(NeighbouringTriangle, 1);
        for m = 1:NumberOfNeighbouringTriangles
            NumberOfRWG = NumberOfRWG + 1;
            Row = ZeroLocations(NeighbouringTriangle(m) - n, :);
            Pos = find(Row' == 1);
            Index1 = OriginalMatrix(Pos(1));
            Index2 = OriginalMatrix(Pos(2));
            Index3 = RotationMatrix(Pos(1));
            Index4 = RotationMatrix(Pos(2));
            CommonEdgePoint1 = tri(NeighbouringTriangle(m), Index3);
            CommonEdgePoint2 = tri(NeighbouringTriangle(m), Index4);
            CornerVertex1 = tri(n, 6 - Index1 - Index2);
            CornerVertex2 = tri(NeighbouringTriangle(m), 6 - Index3 - Index4);
            RWG(NumberOfRWG, :) = ...
                [CornerVertex1 CommonEdgePoint1 CornerVertex2 CommonEdgePoint2 n NeighbouringTriangle(m)];
        end
    end

    ObsoleteRWGs = [];
    for n = 1:size(RWG, 1)
        CommEdgeUnderTest = [RWG(n, 2) RWG(n, 4)];
        Test1 = find((RWG(:, 2) == RWG(n, 2)) & (RWG(:, 4) == RWG(n, 4)));
        Test2 = find((RWG(:, 4) == RWG(n, 2)) & (RWG(:, 2) == RWG(n, 4)));
        Test = unique([Test1; Test2]);
        NoOfSharedCommonEdges = size(Test, 1);
        switch NoOfSharedCommonEdges
            case 1
            case 3
                ObsoleteRWGs = [ObsoleteRWGs; Test(1)];
            case 6
                ConnectionPoint = [x(RWG(n, 2)) y(RWG(n, 2)) z(RWG(n, 2))];
                CommEdgeVec = [x(RWG(n, 4)) y(RWG(n, 4)) z(RWG(n, 4))] - ConnectionPoint;
                ConnectionTriangles = unique([RWG(Test, 5); RWG(Test, 6)]);
                rc_ConnectionTriangles = rc(ConnectionTriangles, :);
                c = rc_ConnectionTriangles - repmat(ConnectionPoint, size(ConnectionTriangles, 1), 1);
                a = repmat(CommEdgeVec, size(ConnectionTriangles, 1), 1);
                lambda = sum(a .* c, 2) ./ sum(a .* a, 2);
                b = c - [lambda .* a(:, 1) lambda .* a(:, 2) lambda .* a(:, 3)];
                VecLength = sqrt(sum(b .* b, 2));
                b = [b(:, 1) ./ VecLength b(:, 2) ./ VecLength b(:, 3) ./ VecLength];
                for n = 1:NoOfSharedCommonEdges
                    Length(n) = norm(b(find(RWG(Test(n), 5) == ConnectionTriangles), :) - ...
                                     b(find(RWG(Test(n), 6) == ConnectionTriangles), :), 2);
                end
                [Y, I] = sort(Length);
                Index = I(end - 2:end);
                ObsoleteRWGs = [ObsoleteRWGs; Test(Index)];
        end
    end

    RWG(ObsoleteRWGs, :) = [];

    if Const.InfGndPlane
        ObsoleteRWGs = find(((z(RWG(:, 2)) < -1e-10) & (z(RWG(:, 4)) <= 1e-10)) | ((z(RWG(:, ...
                                                                                          2)) <= 1e-10) & (z(RWG(:, 4)) < -1e-10)));
        RWG(ObsoleteRWGs, :) = [];
    end

    Mesh.RWG = RWG;
    Mesh.l = sqrt((x(RWG(:, 2)) - x(RWG(:, 4))).^2 + (y(RWG(:, 2)) - y(RWG(:, 4))).^2 + (z(RWG(:, 2)) - ...
                                                                                         z(RWG(:, 4))).^2);
    Mesh.rCommonEdge = ([x(RWG(:, 2)) y(RWG(:, 2)) z(RWG(:, 2))] + [x(RWG(:, 4)) y(RWG(:, 4)) z(RWG(:, ...
                                                                                                    4))]) / 2;

    return
