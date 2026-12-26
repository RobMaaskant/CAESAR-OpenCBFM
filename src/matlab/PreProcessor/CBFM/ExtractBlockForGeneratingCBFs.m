function [Mesh, Geom, GlobalRWGIndex, RWGPortIndicesInMainBlock] = ...
    ExtractBlockForGeneratingCBFs(Const, BlockNo)

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load BlockAndPolygonData NeighboringBlocks TrianglesPerBlock Polygons PrimaryBlocks CBFBlocks BlockArrayPositions;
    cd(Const.ProjectPath);
    cd(Const.OutputDirName);
    load MeshOfEntireStructure Mesh Geom;
    cd(Const.ProjectPath);

    if ~isempty(PrimaryBlocks)
        Index = find(CBFBlocks == BlockNo);
        ExtraBlocks = PrimaryBlocks(Index, find(PrimaryBlocks(Index, :) ~= 0));
        ExtraBlocks = setxor(ExtraBlocks, NeighboringBlocks(BlockNo, :));
        ExtraBlocks(find(ExtraBlocks == 0)) = [];
        Temp = [NeighboringBlocks(BlockNo, find(NeighboringBlocks(BlockNo, :) ~= 0)) ExtraBlocks];
        NeighboringBlocks(BlockNo, 1:length(Temp)) = Temp;
    end

    NoOfBlocksInUnitCell = size(BlockArrayPositions, 1); % If images are used, this info is important
    NoOfTrianglesInUnitCell = length(TrianglesPerBlock);
    TriangleIndexList = [];
    PolygonIndexList = [];
    for SurroundingBlockNo = 1:length(find(NeighboringBlocks(BlockNo, :) ~= 0))
        Block = NeighboringBlocks(BlockNo, SurroundingBlockNo);
        Index = find(TrianglesPerBlock == Block);
        if isempty(Index) % Are the triangles of this neighboring block from an image?
            ImageNo = floor((Block - 1) / NoOfBlocksInUnitCell);
            EquivBlock = Block - ImageNo * NoOfBlocksInUnitCell; % Find equivalent block in unit cell
            Index = find(TrianglesPerBlock == EquivBlock);
            Index = Index + ImageNo * NoOfTrianglesInUnitCell;
        end
        TriangleIndexList = [TriangleIndexList; Index];
        if SurroundingBlockNo == 1
            TrianglesInMainBlock = TriangleIndexList;
        end
        Index = find(Polygons(:, 6) == Block);
        if isempty(Index) % Are the polygons of this neighboring block from an image?
            Index = find(Polygons(:, 6) == EquivBlock);
        end
        PolygonIndexList = [PolygonIndexList; unique(Polygons(Index, 4))];
    end
    Mesh.CellSize = Mesh.CellSize(PolygonIndexList);
    Geom.ResolutionBoundaryNodes = Geom.ResolutionBoundaryNodes(PolygonIndexList);
    Index = find(ismember(Mesh.GNDtriIndex, TriangleIndexList));
    Mesh.GNDtriIndex = Mesh.GNDtriIndex(Index);
    Mesh.GNDtriIndex = find(ismember(TriangleIndexList, Mesh.GNDtriIndex));
    RWGIndexList = find(ismember(Mesh.RWG(:, 5), TriangleIndexList) & ...
                        ismember(Mesh.RWG(:, 6), TriangleIndexList));
    GlobalRWGIndex = RWGIndexList;

    RWGsInMainBlock = find(ismember(Mesh.RWG(:, 5), TrianglesInMainBlock) & ...
                           ismember(Mesh.RWG(:, 6), TrianglesInMainBlock));
    Index = find(ismember(RWGsInMainBlock, Geom.RWGPortIndex));
    RWGPortIndicesInMainBlock = RWGsInMainBlock(Index);

    Mesh.RWG = Mesh.RWG(RWGIndexList, :);
    Geom.RWGPortIndex = find(ismember(RWGIndexList, Geom.RWGPortIndex));
    RWGPortIndicesInMainBlock = find(ismember(RWGIndexList, RWGPortIndicesInMainBlock));
    Mesh.rCommonEdge = Mesh.rCommonEdge(RWGIndexList, :);
    Mesh.l = Mesh.l(RWGIndexList);
    Mesh.tri = Mesh.tri(TriangleIndexList, :);
    NodesIndexList = unique(reshape(Mesh.tri, size(Mesh.tri, 1) * 3, 1));
    PolygonNodes3D = [Geom.x(NodesIndexList) Geom.y(NodesIndexList) Geom.z(NodesIndexList)];
    Index = zeros(max(max(Mesh.RWG(:, 1:4))), 1);
    Index(NodesIndexList) = 1:length(NodesIndexList);
    Mesh.tri = Index(Mesh.tri);
    Mesh.RWG(:, 1:4) = Index(Mesh.RWG(:, 1:4));
    Index = zeros(max(max(Mesh.RWG(:, 5:6))), 1);
    Index(TriangleIndexList) = 1:length(TriangleIndexList);
    Mesh.RWG(:, 5:6) = Index(Mesh.RWG(:, 5:6));
    ObsoleteRWGs = find(sum(Mesh.RWG == 0, 2) > 0);
    for n = 1:length(Geom.RWGPortIndex)
        Index = sum(find(ObsoleteRWGs < Geom.RWGPortIndex(n)));
        Geom.RWGPortIndex(n) = Geom.RWGPortIndex(n) - Index;
    end
    Index(ObsoleteRWGs) = [];
    Mesh.RWG(ObsoleteRWGs, :) = [];
    Mesh.l(ObsoleteRWGs) = [];
    GlobalRWGIndex(ObsoleteRWGs) = [];
    Mesh.rCommonEdge(ObsoleteRWGs, :) = [];
    Mesh.A = Mesh.A(TriangleIndexList);
    Mesh.Normal = Mesh.Normal(TriangleIndexList, :);
    Mesh.r1 = PolygonNodes3D(Mesh.tri(:, 1), :);
    Mesh.r2 = PolygonNodes3D(Mesh.tri(:, 2), :);
    Mesh.r3 = PolygonNodes3D(Mesh.tri(:, 3), :);
    Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
    Geom.x = PolygonNodes3D(:, 1);
    Geom.y = PolygonNodes3D(:, 2);
    Geom.z = PolygonNodes3D(:, 3);
    Geom.Polygons = [];
    for n = 1:length(PolygonIndexList)
        Index = find(Polygons(:, 4) == PolygonIndexList(n));
        Geom.Polygons = [Geom.Polygons; Polygons(Index, 1:3) n * ones(length(Index), 1)];
    end
    Geom.Ports = Mesh.rCommonEdge(Geom.RWGPortIndex, :);

    return
