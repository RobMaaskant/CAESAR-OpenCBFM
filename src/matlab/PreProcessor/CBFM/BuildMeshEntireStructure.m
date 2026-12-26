function [Geom, Mesh] = BuildMeshEntireStructure(CBFM, Const)

    Polygons = [];
    ResolutionBoundaryNodes = [];
    PolygonNodes3D = [];
    TrianglesPerBlock = [];
    TrianglesPerPolygon = [];
    BlockList = [];

    CellSize = [];
    NumberOfTriPerPolygon = [];
    NumberOfGNDTriPerPolygon = [];
    tri = [];
    GNDtriIndex = [];
    RWG = [];
    l = [];
    rCommonEdge = [];
    A = [];
    Normal = [];

    Display(Const, '3) Collecting and aggregation of blocks: removing coinciding nodes and renumber RWG and triangle nodes...');
    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load BlockAndPolygonData BlockArrayPositions NoOfSubarrays;
    cd(Const.ProjectPath);
    NumberOfTriangles = 0;
    if NoOfSubarrays > 1 % MLCBFM, mesh only one subarray
        BlockArrayPositions = BlockArrayPositions(1:end / NoOfSubarrays, :);
        CBFM.TotalNumberOfBlocks = CBFM.TotalNumberOfBlocks / NoOfSubarrays;
        CBFM.EqualBlocks(find(CBFM.EqualBlocks > CBFM.TotalNumberOfBlocks)) = 0;
        CBFM.NeighboringBlocks = CBFM.NeighboringBlocks(1:end / NoOfSubarrays, :);
    end
    for BlockNo = 1:CBFM.TotalNumberOfBlocks
        cd(Const.ProjectPath);
        cd([Const.OutputDirName '/Temp']);
        if isempty(intersect(BlockList, BlockNo))
            Index = find(sum(CBFM.EqualBlocks == BlockNo, 2));
            if ~isempty(Index)
                BlockList = [BlockList CBFM.EqualBlocks(Index, :)];
            end
            load(['MeshOfBlock' num2str(BlockNo) '.mat'], 'Mesh', 'Geom');
        else
            [a, b] = find(CBFM.EqualBlocks == BlockNo);
            Index = find(CBFM.EqualBlocks(a, :) ~= 0);
            BlkNo = min(CBFM.EqualBlocks(a, Index));
            load(['MeshOfBlock' num2str(BlkNo) '.mat'], 'Mesh', 'Geom');
            Offset = BlockArrayPositions(BlockNo, :) - BlockArrayPositions(BlkNo, :);
            Geom.x = Geom.x + Offset(1);
            Geom.y = Geom.y + Offset(2);
            Geom.z = Geom.z + Offset(3);
            Geom.Polygons = [Geom.Polygons(:, 1) + Offset(1) Geom.Polygons(:, 2) + Offset(2)...
                             Geom.Polygons(:, 3) + Offset(3) Geom.Polygons(:, 4)];
            Mesh.rCommonEdge = [Mesh.rCommonEdge(:, 1) + Offset(1) Mesh.rCommonEdge(:, 2) + Offset(2)...
                                Mesh.rCommonEdge(:, 3) + Offset(3)];
        end
        cd(Const.ProjectPath);
        if isempty(Polygons)
            Polygons = Geom.Polygons;
            tri = Mesh.tri;
            GNDtriIndex = Mesh.GNDtriIndex;
            RWG = Mesh.RWG;
        else
            Polygons = [Polygons; Geom.Polygons(:, 1:3) Geom.Polygons(:, 4) + Polygons(end, end)];
            GNDtriIndex = [GNDtriIndex; Mesh.GNDtriIndex + size(tri, 1)];
            RWG = [RWG; Mesh.RWG(:, 1:4) + size(PolygonNodes3D, 1)  Mesh.RWG(:, 5:6) + size(tri, 1)];
            tri = [tri; Mesh.tri + max(max(tri))];
        end
        TrianglesPerBlock = [TrianglesPerBlock; BlockNo * ones(size(Mesh.tri, 1), 1)];
        % Extraction indexes these settings by polygon, even for uniform blocks.
        polygonCount = max(Geom.Polygons(:, 4));
        if isscalar(Geom.ResolutionBoundaryNodes)
            Geom.ResolutionBoundaryNodes = repmat(Geom.ResolutionBoundaryNodes, polygonCount, 1);
        end
        if isscalar(Mesh.CellSize)
            Mesh.CellSize = repmat(Mesh.CellSize, polygonCount, 1);
        end
        ResolutionBoundaryNodes = [ResolutionBoundaryNodes; Geom.ResolutionBoundaryNodes];
        CellSize = [CellSize; Mesh.CellSize];
        PolygonNodes3D = [PolygonNodes3D; Geom.x Geom.y Geom.z];
        l = [l; Mesh.l];
        rCommonEdge = [rCommonEdge; Mesh.rCommonEdge];
        A = [A; Mesh.A];
        Normal = [Normal; Mesh.Normal];
    end

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    save BlockAndPolygonData TrianglesPerBlock -append;
    cd(Const.ProjectPath);

    [PolygonNodes3D, tri, ListOfEqualNodeNumbers, ListOfEqualNodes, RWG] = ...
        TriRWGRenumberingForTouchingMeshes(PolygonNodes3D, tri, RWG);

    ConnectionRWGList = [];
    rCommonEdgeList = [];
    lList = [];
    Display(Const, '4) Generating RWGs for realizing an electrical connection between blocks...');
    if ~isempty(ListOfEqualNodes)
        [ConnectionTriangleIndices, Columns] = find(sum(ismember(tri, ListOfEqualNodeNumbers), 2) > 1);

        ConnectionTriangles = tri(ConnectionTriangleIndices, :);
        % Find nodeindices that make up the connectiontriangles
        PolygonNodesIndex = unique(ConnectionTriangles);
        % Some of connection nodes are not part of connection triangles -> remove them
        ListOfEqualNodeNumbers(find(~ismember(ListOfEqualNodeNumbers, PolygonNodesIndex))) = [];
        % Build node list of only involving nodes of connection triangles
        ConnectionPolygonNodes3D = PolygonNodes3D(PolygonNodesIndex, :);
        Index = zeros(1, max(PolygonNodesIndex));
        Index(PolygonNodesIndex) = 1:length(PolygonNodesIndex);
        % Renumber ConnectionTriangles to match with list of connectionpolygonnodes3D
        ConnectionTriangles = Index(ConnectionTriangles);
        ListOfEqualNodeNumbers = Index(ListOfEqualNodeNumbers); % Renumber ListOfEqualNodeNumbers
        ConnectionGNDtriIndex = ConnectionTriangleIndices(find(ismember(ConnectionTriangleIndices, ...
                                                                        GNDtriIndex)));
        for n = 1:length(ConnectionGNDtriIndex)
            ConnectionGNDtriIndex(n) = find(ConnectionGNDtriIndex(n) == ConnectionTriangleIndices);
        end
        ConnTrianglesPerBlock = TrianglesPerBlock(ConnectionTriangleIndices);

        % List of connection triangles that have two nodes in common, which are connected to each other
        % (global triangle numbering)
        TriangleGroups = [];
        RowCount = 0;
        for n = 1:length(ListOfEqualNodeNumbers) % Walk along the connection nodes (lines)
            FirstNodeUnderTest = ListOfEqualNodeNumbers(n);
            % Select triangles that share an equal node number
            [Row, Column] = find(ConnectionTriangles == FirstNodeUnderTest);
            TrianglesUnderTest = ConnectionTriangles(Row, :);
            % Select from these triangles, those that share one more node of the equal node number list
            % (local numbering)
            Index = find(ismember(ListOfEqualNodeNumbers, TrianglesUnderTest));
            for m = 1:length(Index)
                SecondNodeUnderTest = ListOfEqualNodeNumbers(Index(m));
                if FirstNodeUnderTest ~= SecondNodeUnderTest
                    [SubRowIndex, Column2] = find(TrianglesUnderTest == SecondNodeUnderTest);
                    TriangleGroup = Row(SubRowIndex).';
                    % Don't add triangles that are in the same block
                    if length(unique(ConnTrianglesPerBlock(TriangleGroup))) == length(TriangleGroup)
                        RowCount = RowCount + 1;
                        TriangleGroups(RowCount, 1:length(TriangleGroup)) = TriangleGroup;
                    end
                end
            end
        end
        % Remove triangle groups that appear twice or even more
        TriangleGroups = unique(sort(TriangleGroups, 2), 'rows');
        % Remove triangles from triangle groups that are under the inf. groundplane
        Index = find(ismember(TriangleGroups, ConnectionGNDtriIndex));
        TriangleGroups(Index) = 0;
        % Triangle groups with single triangles or less can be removed
        [Row, Column] = find(sum(TriangleGroups ~= 0, 2) <= 1);
        TriangleGroups(Row, :) = [];
        % BlockGroups indicate the blocks that belong to the triangle groups (global block numbering)
        BlockGroups = zeros(size(TriangleGroups));
        Index = find(TriangleGroups ~= 0);
        BlockGroups(Index) = ConnTrianglesPerBlock(TriangleGroups(Index));
        BlockGroups = sort(BlockGroups, 2);
        % Variable "Lines" indicate triangle groups having the same surrounding blocks
        [a, b, Lines] = unique(BlockGroups, 'rows');
        ConnectionRWGList = [];
        rCommonEdgeList = [];
        lList = [];
        TrianglesDone = [];
        EqualBlocks = CBFM.EqualBlocks;
        for LineNo = 1:max(Lines)
            % Find triangles belonging to a line with LineNo
            TrianglesToBeRWGed = unique(TriangleGroups(find(Lines == LineNo), :));
            TrianglesToBeRWGed(find(TrianglesToBeRWGed == 0)) = [];
            if ~isempty(TrianglesDone)
                [a, b, c] = intersect(TrianglesToBeRWGed, TrianglesDone(:, 1));
                % Have ALL these triangles already been used before?
                if length(a) == length(TrianglesToBeRWGed)
                    % If so, did they belong to the same line?
                    if length(TrianglesDone(c, 2)) ~= length(unique(TrianglesDone(c, 2)))
                        % Remove triangles that have been done before for a single line. Sometimes
                        % triangles
                        TrianglesToBeRWGed = [];
                        % have been done but for different lines. When these
                        % triangles appear for a seperate line, they need
                        % to be done again for this seperate line
                    end
                end
            end
            if size(TrianglesToBeRWGed, 2) > 1
                TrianglesToBeRWGed = TrianglesToBeRWGed.';
            end
            % Store triangles that have
            TrianglesDone = [TrianglesDone; TrianglesToBeRWGed LineNo * ones(length(TrianglesToBeRWGed), ...
                                                                             1)];
            % been done including its associated line number
            if ~isempty(TrianglesToBeRWGed)
                Mesh.tri = ConnectionTriangles(TrianglesToBeRWGed, :);
                Temp = reshape(Mesh.tri, size(Mesh.tri, 1) * size(Mesh.tri, 2), 1);
                [a, b, c] = setxor(Temp, ListOfEqualNodeNumbers);
                ExtraNodes = Temp(b);
                EqualNodeNumbers = [ListOfEqualNodeNumbers ExtraNodes.'];
                Temp = zeros(max(EqualNodeNumbers), 1);
                Temp(EqualNodeNumbers) = 1:length(EqualNodeNumbers);
                Mesh.tri = Temp(Mesh.tri);
                Geom.x = ConnectionPolygonNodes3D(EqualNodeNumbers, 1);
                Geom.y = ConnectionPolygonNodes3D(EqualNodeNumbers, 2);
                Geom.z = ConnectionPolygonNodes3D(EqualNodeNumbers, 3);
                Mesh.r1 = [Geom.x(Mesh.tri(:, 1)) Geom.y(Mesh.tri(:, 1)) Geom.z(Mesh.tri(:, 1))];
                Mesh.r2 = [Geom.x(Mesh.tri(:, 2)) Geom.y(Mesh.tri(:, 2)) Geom.z(Mesh.tri(:, 2))];
                Mesh.r3 = [Geom.x(Mesh.tri(:, 3)) Geom.y(Mesh.tri(:, 3)) Geom.z(Mesh.tri(:, 3))];
                Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
                MeshTemp = BuildListOfRWG(Const, Mesh, Geom);
                RWGNodes = EqualNodeNumbers(MeshTemp.RWG(:, 1:4));
                RWGTri = TrianglesToBeRWGed(MeshTemp.RWG(:, 5:6));
                if size(RWGTri, 2) == 2
                    ConnectionRWGs = [RWGNodes RWGTri];
                else
                    ConnectionRWGs = [RWGNodes RWGTri.'];
                end
                Temp = ConnTrianglesPerBlock(ConnectionRWGs(:, [5 6]));
                if size(Temp, 2) == 2
                    % Find and remove RWGs within the same block, because they are already RWGed
                    [Row, Column] = find(Temp(:, 1) == Temp(:, 2));
                else
                    [Row, Column] = find(Temp(1) == Temp(2));
                end
                ConnectionRWGs(Row, :) = [];

                rOffsetGlobal = [0 0 0];
                rOffsetList = [0 0 0];
                cd(Const.ProjectPath);
                cd([Const.OutputDirName '/Temp']);
                save ConnRWGData ConnectionPolygonNodes3D ConnTrianglesPerBlock ...
                    ConnectionTriangles ConnectionTriangleIndices EqualBlocks ConnectionRWGs BlockArrayPositions;
                runNative('recursivemapping', 'ConnRWGData.mat');
                load('ConnectionRWGs.mat', 'ConnectionRWGs');
                cd(Const.ProjectPath);
                ConnectionRWGList = [ConnectionRWGList; ConnectionRWGs];
                rCommonEdgeList = [rCommonEdgeList; (ConnectionPolygonNodes3D(ConnectionRWGs(:, 2), :) + ...
                                                     ConnectionPolygonNodes3D(ConnectionRWGs(:, 4), :)) / 2];
                lCommon = ConnectionPolygonNodes3D(ConnectionRWGs(:, 2), :) - ...
                    ConnectionPolygonNodes3D(ConnectionRWGs(:, 4), :);
                lList = [lList; sqrt(lCommon(:, 1).^2 + lCommon(:, 2).^2 + lCommon(:, 3).^2)];
                TrianglesDone = [TrianglesDone; [ConnectionRWGs(:, 5); ConnectionRWGs(:, 6)] LineNo * ...
                                 ones(2 * size(ConnectionRWGs, 1), 1)];
            end
        end
    end
    if ~isempty(ConnectionRWGList)
        if size(ConnectionRWGList, 1) == 1
            % Renumber to obtain global numbering
            ConnectionRWGList = ...
                [PolygonNodesIndex(ConnectionRWGList(1:4)).' ConnectionTriangleIndices(ConnectionRWGList(5:6)).'];
        else
            % Renumber to obtain global numbering
            ConnectionRWGList = [PolygonNodesIndex(ConnectionRWGList(:, ...
                                                                     [1:4])) ConnectionTriangleIndices(ConnectionRWGList(:, [5 6]))];
        end
    end

    if CBFM.PostTaperFunctionType == 3 | CBFM.PostTaperFunctionType == 4
        Mesh.ConnectionRWGs = [1:size(ConnectionRWGList, 1)] + size(RWG, 1);
    elseif CBFM.PostTaperFunctionType == 5
        Mesh.ConnectionRWGs = [1:size(ConnectionRWGList, 1)] + size(RWG, 1);
        ConnTri = [ConnectionRWGList(:, 5); ConnectionRWGList(:, 6)];
        % Strip of Connection RWGs
        Mesh.ConnectionRWGs = unique([Mesh.ConnectionRWGs, find(sum(ismember(RWG(:, [5 6]), ConnTri), ...
                                                                    2) > 0).']);
    end

    RWG = [RWG; ConnectionRWGList];
    rCommonEdge = [rCommonEdge; rCommonEdgeList];
    l = [l; lList];

    Mesh.r1 = PolygonNodes3D(tri(:, 1), :);
    Mesh.r2 = PolygonNodes3D(tri(:, 2), :);
    Mesh.r3 = PolygonNodes3D(tri(:, 3), :);
    Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;

    Mesh.CellSize = CellSize;
    Mesh.tri = tri;
    Mesh.GNDtriIndex = GNDtriIndex;

    Geom.Polygons = Polygons;
    Geom.ResolutionBoundaryNodes = ResolutionBoundaryNodes;
    Geom.Ports = GeneratePortList(CBFM);
    Geom.x = PolygonNodes3D(:, 1);
    Geom.y = PolygonNodes3D(:, 2);
    Geom.z = PolygonNodes3D(:, 3);

    Mesh.RWG = RWG;
    Mesh.l = l;
    Mesh.rCommonEdge = rCommonEdge;
    Mesh.A = A;
    Mesh.Normal = Normal;

    return
