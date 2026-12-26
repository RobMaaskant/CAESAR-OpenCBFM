function MeshBlocks(CBFM, Const, Geom)

    ProjectPath = Const.ProjectPath;

    cd(ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load BlockAndPolygonData BlockArrayPositions NeighboringBlockTypes;
    if exist('MeshOfBlock1.mat')
        delete('MeshOfBlock*.mat');
    end
    cd(ProjectPath);

    BlockList = [];
    Display(Const, ' ');
    Display(Const, 'Efficient meshing of the entire structure:');
    NumberOfBlockTypes = size(CBFM.Block, 2);
    % Blocks attached to the GND need to be defined as seperate block types
    Display(Const, ['1) Meshing ' num2str(NumberOfBlockTypes) ' user defined building blocks...']);
    for BlockType = 1:NumberOfBlockTypes
        Geom.Polygons = CBFM.Block(BlockType).Polygons;
        if ~isempty(find(Geom.Polygons(:, 3).^2 < 1e-20)) & Const.InfGndPlane & ...
                isempty(find(CBFM.Block(BlockType).BlockArrayPositions(:, 3) == 0))
            Const.InfGndPlane = false;
            Geom.ResolutionBoundaryNodes = CBFM.Block(BlockType).ResolutionBoundaryNodes;
            Mesh.CellSize = CBFM.Block(BlockType).CellSize;
            [Mesh, Geom, BoundaryNodes3D] = MeshGeometry(Mesh, Geom, Const);
            Const.InfGndPlane = true;
        else
            Geom.ResolutionBoundaryNodes = CBFM.Block(BlockType).ResolutionBoundaryNodes;
            Mesh.CellSize = CBFM.Block(BlockType).CellSize;
            [Mesh, Geom, BoundaryNodes3D] = MeshGeometry(Mesh, Geom, Const);
        end
        Mesh = BuildListOfRWG(Const, Mesh, Geom);
        Geom.Ports = CBFM.Block(BlockType).Ports;
        [Mesh, Geom] = DefinePortPolarityUniquely(Mesh, Geom);

        cd(ProjectPath);
        cd([Const.OutputDirName '/Temp']);
        FileName = ['MeshOfBlockType' num2str(BlockType) '.mat'];
        save(FileName, 'Mesh', 'Geom', 'BoundaryNodes3D');
        cd(ProjectPath);
    end

    Display(Const, ['2) Meshing ' num2str(CBFM.TotalNumberOfBlocks) ' array blocks, if possible, translation symmetry will be used...']);
    progressStep = max(1, ceil(CBFM.TotalNumberOfBlocks / 5));
    for BlockNo = 1:CBFM.TotalNumberOfBlocks
        Polygons = [];
        BoundaryNodes = [];
        if isempty(intersect(BlockList, BlockNo))
            Index = find(sum(CBFM.EqualBlocks == BlockNo, 2));
            if ~isempty(Index)
                BlockList = [BlockList CBFM.EqualBlocks(Index, :)];
            end
            cd(ProjectPath);
            cd([Const.OutputDirName '/Temp']);
            for m = 1:length(find(CBFM.NeighboringBlocks(BlockNo, :) ~= 0))
                Offset = BlockArrayPositions(CBFM.NeighboringBlocks(BlockNo, m), :);
                FileName = ['MeshOfBlockType' num2str(NeighboringBlockTypes(BlockNo, m)) '.mat'];
                if m == 1
                    load(FileName, 'Mesh', 'Geom', 'BoundaryNodes3D');
                    Polygons = [Geom.Polygons(:, 1) + Offset(1) Geom.Polygons(:, 2) + Offset(2) ...
                                Geom.Polygons(:, 3) + Offset(3) Geom.Polygons(:, 4)];
                    MainBlockNodes = [Geom.x + Offset(1) Geom.y + Offset(2) Geom.z + Offset(3)];
                    BoundaryNodes = [BoundaryNodes3D(:, 1) + Offset(1) BoundaryNodes3D(:, 2) + Offset(2) ...
                                     BoundaryNodes3D(:, 3) + Offset(3) BoundaryNodes3D(:, 4)];
                    MainBlockResBoundaryNodes = Geom.ResolutionBoundaryNodes;
                    MainBlockCellSize = Mesh.CellSize;
                    MainBlockTri = Mesh.tri;
                    MainBlockRWG.RWG = Mesh.RWG;
                    MainBlockRWG.l = Mesh.l;
                    MainBlockRWG.rCommonEdge = [Mesh.rCommonEdge(:, 1) + Offset(1) ...
                                                Mesh.rCommonEdge(:, 2) + Offset(2) Mesh.rCommonEdge(:, ...
                                                                                                    3) + Offset(3)];
                    MainBlockRWG.A = Mesh.A;
                    MainBlockRWG.Normal = Mesh.Normal;
                    MainBlockPolygons = Geom.Polygons;
                    NumberOfPolygonsInMainBlock = Geom.Polygons(end, end);
                else
                    load(FileName, 'Geom', 'BoundaryNodes3D');
                    Polygons = [Polygons; Geom.Polygons(:, 1) + Offset(1) Geom.Polygons(:, 2) + ...
                                Offset(2) ...
                                Geom.Polygons(:, 3) + Offset(3) Geom.Polygons(:, 4) + Polygons(end, end)];
                    BoundaryNodes = [BoundaryNodes; BoundaryNodes3D(:, 1) + Offset(1) BoundaryNodes3D(:, ...
                                                                                                      2) + Offset(2) ...
                                     BoundaryNodes3D(:, 3) + Offset(3) BoundaryNodes3D(:, 4) + ...
                                     BoundaryNodes(end, end)];
                end
            end
            cd(ProjectPath);

            Geom.Polygons = Polygons;
            RotationMatrices = ComputeRotationMatrices(Geom.Polygons);
            ConnectionNodes3D = GenerateAllPolygonConnectionNodes(Geom.Polygons, BoundaryNodes, ...
                                                                  RotationMatrices);
            NodesPerPolygon = RemoveCoincidingNodesPerPolygon([BoundaryNodes; ConnectionNodes3D]);

            ExtraNodes = [];
            for n = 1:NumberOfPolygonsInMainBlock
                PolygonNodes = NodesPerPolygon(find(NodesPerPolygon(:, 4) == n), 1:3);
                PolygonBoundaryNodes = BoundaryNodes(find(BoundaryNodes(:, 4) == n), 1:3);
                [a, b, c] = setxor(single(PolygonNodes), single(PolygonBoundaryNodes), 'rows');
                ExtraNodes = [ExtraNodes; PolygonNodes(b, :)];
            end
            [Tri, Nodes3D, MainBlockRWG] = AddNodesToMesh(MainBlockTri, MainBlockNodes, ExtraNodes, ...
                                                          MainBlockRWG, Const.InfGndPlane);
            Mesh.tri = Tri;
            Mesh.r1 = Nodes3D(Mesh.tri(:, 1), :);
            Mesh.r2 = Nodes3D(Mesh.tri(:, 2), :);
            Mesh.r3 = Nodes3D(Mesh.tri(:, 3), :);
            Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) ./ 3;
            [A, Normal] = AreaNormalTriangle(Mesh.r1, Mesh.r2, Mesh.r3);
            Mesh.A = A;
            Mesh.Normal = Normal;
            Geom.x = Nodes3D(:, 1);
            Geom.y = Nodes3D(:, 2);
            Geom.z = Nodes3D(:, 3);
            Geom.ResolutionBoundaryNodes = MainBlockResBoundaryNodes;
            Mesh.CellSize = MainBlockCellSize;
            if Const.InfGndPlane
                Mesh.GNDtriIndex = find(Mesh.rc(:, 3) < 1e-10);
            end
            Mesh.RWG = MainBlockRWG.RWG;
            Mesh.l = MainBlockRWG.l;
            Mesh.rCommonEdge = MainBlockRWG.rCommonEdge;

            cd(ProjectPath);
            cd([Const.OutputDirName '/Temp']);
            save(['MeshOfBlock' num2str(BlockNo) '.mat'], 'Mesh', 'Geom');
            cd(ProjectPath);
        end
        if mod(BlockNo, progressStep) == 0 || BlockNo == CBFM.TotalNumberOfBlocks
            fprintf('Meshed %d of %d blocks\n', BlockNo, CBFM.TotalNumberOfBlocks);
        end
    end

    return
