function [FlippedNodes, FlippedTriangles] = GenerateGNDConnectionTriangles(Tri, PolygonNodes3D)

    FlippedNodes = [];
    FlippedTriangles = [];
    ListOfFlippedNodes = [];
    Counter = 1;
    Temp = [PolygonNodes3D(Tri(:, 1), 3) PolygonNodes3D(Tri(:, 2), 3) PolygonNodes3D(Tri(:, 3), 3)];
    GroundTriangleIndex = find(sum(Temp < 1e-10, 2) == 2);
    NoOfGroundTriangles = size(GroundTriangleIndex, 1);
    GNDTriCount = [];
    for n = 1:NoOfGroundTriangles
        TriangleUnderTest = Tri(GroundTriangleIndex(n), :);
        TriangleNodeIndexToBeFlipped = find(abs(PolygonNodes3D(TriangleUnderTest, 3)) > 1e-10);
        TriangleNodeToBeFlipped = TriangleUnderTest(TriangleNodeIndexToBeFlipped);
        Index = find(ListOfFlippedNodes == TriangleNodeToBeFlipped);
        if isempty(Index)
            ListOfFlippedNodes = [ListOfFlippedNodes TriangleNodeToBeFlipped];
            FlippedTriangle = TriangleUnderTest;
            FlippedTriangle(TriangleNodeIndexToBeFlipped) = size(PolygonNodes3D, 1) + Counter;
            Counter = Counter + 1;
            FlippedNode = [PolygonNodes3D(TriangleNodeToBeFlipped, 1:2) ...
                           -PolygonNodes3D(TriangleNodeToBeFlipped, 3)];
            FlippedNodes = [FlippedNodes; FlippedNode];
            FlippedTriangles = [FlippedTriangles; FlippedTriangle];
        else
            FlippedTriangle = TriangleUnderTest;
            FlippedTriangle(TriangleNodeIndexToBeFlipped) = size(PolygonNodes3D, 1) + Index;
            FlippedTriangles = [FlippedTriangles; FlippedTriangle];
        end
    end

    return
