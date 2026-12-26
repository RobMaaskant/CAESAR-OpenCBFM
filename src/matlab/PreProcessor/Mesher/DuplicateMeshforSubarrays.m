function [Mesh, Geom] = DuplicateMeshforSubarrays(Mesh, Geom, Array, Const)

    SubarrayOffsetPositions = Array.SubarrayOffsetPositions;
    NoOfOffsetPositions = size(SubarrayOffsetPositions, 1);
    Ports = Geom.Ports;
    Polygons = Geom.Polygons;
    ResolutionBoundaryNodes = Geom.ResolutionBoundaryNodes;
    x = Geom.x;
    y = Geom.y;
    z = Geom.z;
    RWGPortIndex = Geom.RWGPortIndex;
    CellSize = Mesh.CellSize;
    r1 = Mesh.r1;
    r2 = Mesh.r2;
    r3 = Mesh.r3;
    rc = Mesh.rc;
    A = Mesh.A;
    Normal = Mesh.Normal;
    GNDtriIndex = Mesh.GNDtriIndex;
    tri = Mesh.tri;
    RWG = Mesh.RWG;
    l = Mesh.l;
    rCommonEdge = Mesh.rCommonEdge;
    if Array.MLCBFM
        cd(Const.ProjectPath);
        cd([Const.OutputDirName '/Temp']);
        load BlockAndPolygonData TrianglesPerBlock;
        cd(Const.ProjectPath);
        TrianglesPerBlockTemp = TrianglesPerBlock;
    end
    for n = 1:NoOfOffsetPositions
        Ports = [Ports; Geom.Ports(:, 1) + SubarrayOffsetPositions(n, 1) Geom.Ports(:, 2) + ...
                 SubarrayOffsetPositions(n, 2) Geom.Ports(:, 3) + SubarrayOffsetPositions(n, 3)];
        Polygons = [Polygons; Geom.Polygons(:, 1) + SubarrayOffsetPositions(n, 1) Geom.Polygons(:, 2) + ...
                    SubarrayOffsetPositions(n, 2) Geom.Polygons(:, 3) + SubarrayOffsetPositions(n, ...
                                                                                                3) Geom.Polygons(:, 4) + Polygons(end, end)];
        ResolutionBoundaryNodes = [ResolutionBoundaryNodes; Geom.ResolutionBoundaryNodes];
        x = [x; Geom.x + SubarrayOffsetPositions(n, 1)];
        y = [y; Geom.y + SubarrayOffsetPositions(n, 2)];
        z = [z; Geom.z + SubarrayOffsetPositions(n, 3)];
        RWGPortIndex = [RWGPortIndex Geom.RWGPortIndex + size(Mesh.RWG, 1) * n];
        CellSize = [CellSize; Mesh.CellSize];
        r1 = [r1; Mesh.r1(:, 1) + SubarrayOffsetPositions(n, 1) Mesh.r1(:, 2) + ...
              SubarrayOffsetPositions(n, 2) Mesh.r1(:, 3) + SubarrayOffsetPositions(n, 3)];
        r2 = [r2; Mesh.r2(:, 1) + SubarrayOffsetPositions(n, 1) Mesh.r2(:, 2) + ...
              SubarrayOffsetPositions(n, 2) Mesh.r2(:, 3) + SubarrayOffsetPositions(n, 3)];
        r3 = [r3; Mesh.r3(:, 1) + SubarrayOffsetPositions(n, 1) Mesh.r3(:, 2) + ...
              SubarrayOffsetPositions(n, 2) Mesh.r3(:, 3) + SubarrayOffsetPositions(n, 3)];
        rc = [rc; Mesh.rc(:, 1) + SubarrayOffsetPositions(n, 1) Mesh.rc(:, 2) + ...
              SubarrayOffsetPositions(n, 2) Mesh.rc(:, 3) + SubarrayOffsetPositions(n, 3)];
        A = [A; Mesh.A];
        Normal = [Normal; Mesh.Normal];
        GNDtriIndex = [GNDtriIndex; Mesh.GNDtriIndex + size(Mesh.tri, 1) * n];
        tri = [tri; Mesh.tri + size(Geom.x, 1) * n];
        RWG = [RWG; Mesh.RWG(:, [1 2 3 4]) + size(Geom.x, 1) * n Mesh.RWG(:, [5 6]) + size(Mesh.tri, ...
                                                                                           1) * n];
        l = [l; Mesh.l];
        rCommonEdge = [rCommonEdge; Mesh.rCommonEdge(:, 1) + SubarrayOffsetPositions(n, ...
                                                                                     1) Mesh.rCommonEdge(:, 2) + SubarrayOffsetPositions(n, 2) Mesh.rCommonEdge(:, 3) + ...
                       SubarrayOffsetPositions(n, 3)];
        if Array.MLCBFM
            TrianglesPerBlockTemp = [TrianglesPerBlockTemp; TrianglesPerBlock + TrianglesPerBlockTemp(end)];
        end
    end
    Geom.Ports = Ports;
    Geom.Polygons = Polygons;
    Geom.ResolutionBoundaryNodes = ResolutionBoundaryNodes;
    Geom.x = x;
    Geom.y = y;
    Geom.z = z;
    Geom.RWGPortIndex = RWGPortIndex;
    Mesh.CellSize = CellSize;
    Mesh.r1 = r1;
    Mesh.r2 = r2;
    Mesh.r3 = r3;
    Mesh.rc = rc;
    Mesh.A = A;
    Mesh.Normal = Normal;
    Mesh.GNDtriIndex = GNDtriIndex;
    Mesh.tri = tri;
    Mesh.RWG = RWG;
    Mesh.l = l;
    Mesh.rCommonEdge = rCommonEdge;
    if Array.MLCBFM
        TrianglesPerBlock = TrianglesPerBlockTemp;
        cd(Const.ProjectPath);
        cd([Const.OutputDirName '/Temp']);
        save BlockAndPolygonData TrianglesPerBlock -append;
        cd(Const.ProjectPath);
    end

    return
