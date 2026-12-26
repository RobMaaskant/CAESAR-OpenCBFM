function CBFM = AnalyzeBlockStructureAndSymmetry(CBFM, Array, ProjectPath, OutputDirName)

    NumberOfBlockTypes = size(CBFM.Block, 2);
    Polygons = [];
    BlockArrayPositions = [];
    BlockType = [];
    PolygonCounter = 0;
    BlockCounter = 0;

    for n = 1:NumberOfBlockTypes
        NumberOfBlockPolygons = size(CBFM.Block(n).Polygons, 1);
        for m = 1:size(CBFM.Block(n).BlockArrayPositions, 1)
            Polygons = [Polygons; ...
                        CBFM.Block(n).Polygons(:, 1) + CBFM.Block(n).BlockArrayPositions(m, 1) ...
                        CBFM.Block(n).Polygons(:, 2) + CBFM.Block(n).BlockArrayPositions(m, 2) ...
                        CBFM.Block(n).Polygons(:, 3) + CBFM.Block(n).BlockArrayPositions(m, 3) ...
                        CBFM.Block(n).Polygons(:, 4) + PolygonCounter ...
                        repmat(n, NumberOfBlockPolygons, 1) repmat(m, NumberOfBlockPolygons, 1) + ...
                        BlockCounter];
            PolygonCounter = Polygons(end, 4);
            BlockType = [BlockType n];
            BlockArrayPositions = [BlockArrayPositions; CBFM.Block(n).BlockArrayPositions(m, :)];
        end
        BlockCounter = Polygons(end, 6);
    end

    if Array.MLCBFM % Do it also for tiles
        PolygonsAllTiles = [];
        BlockTypeAllTiles = [];
        BlockArrayPositionsTiles = [];
        PolygonCounter = 0;
        BlockCounter = 0;
        SubarrayOffsetPositions = [0 0 0; Array.SubarrayOffsetPositions];
        NumberOfTilePolygons = size(Polygons, 1);
        for m = 1:size(SubarrayOffsetPositions, 1)
            PolygonsAllTiles = [PolygonsAllTiles; ...
                                Polygons(:, 1) + SubarrayOffsetPositions(m, 1) ...
                                Polygons(:, 2) + SubarrayOffsetPositions(m, 2) ...
                                Polygons(:, 3) + SubarrayOffsetPositions(m, 3) ...
                                Polygons(:, 4) + PolygonCounter Polygons(:, 5) Polygons(:, 6) + BlockCounter];
            PolygonCounter = PolygonsAllTiles(end, 4);
            BlockTypeAllTiles = [BlockTypeAllTiles BlockType];
            BlockArrayPositionsTiles = [BlockArrayPositionsTiles; BlockArrayPositions(:, 1) + ...
                                        SubarrayOffsetPositions(m, 1) BlockArrayPositions(:, 2) + SubarrayOffsetPositions(m, ...
                                                                                                                          2) BlockArrayPositions(:, 3) + SubarrayOffsetPositions(m, 3)];
            BlockCounter = PolygonsAllTiles(end, 6);
        end
        BlockArrayPositions = BlockArrayPositionsTiles;
        Polygons = PolygonsAllTiles;
        BlockType = BlockTypeAllTiles;
    end

    TotalNumberOfBlocks = Polygons(end, 6);
    for n = 1:TotalNumberOfBlocks
        PolygonsInsideBlockn = Polygons(find(Polygons(:, 6) == n), :);
        PolygonsOutsideBlockn = Polygons(find(Polygons(:, 6) ~= n), :);
        Index = [];
        for m = 1:size(PolygonsInsideBlockn, 1)
            Diff = [PolygonsOutsideBlockn(:, 1) - PolygonsInsideBlockn(m, 1) ...
                    PolygonsOutsideBlockn(:, 2) - PolygonsInsideBlockn(m, 2) ...
                    PolygonsOutsideBlockn(:, 3) - PolygonsInsideBlockn(m, 3)];
            Index = [Index; find((Diff(:, 1).^2 + Diff(:, 2).^2 + Diff(:, 3).^2) < 1e-20)];
        end
        Temp = unique(PolygonsOutsideBlockn(Index, 6).');
        NeighboringBlocks(n, 1:length(Temp) + 1) = [n Temp];
        Temp = BlockType(NeighboringBlocks(n, find(NeighboringBlocks(n, :) ~= 0)));
        NeighboringBlockTypes(n, 1:length(Temp)) = Temp;
    end

    EqualBlocks = [];
    Count = 1;
    for n = 1:TotalNumberOfBlocks
        if sum(sum(EqualBlocks == n)) == 0
            Equal = [];
            Index = find(NeighboringBlocks(n, :) ~= 0);
            RefBlockPositions = BlockArrayPositions(NeighboringBlocks(n, Index), :);
            RefBlockPositions = [RefBlockPositions(:, 1) - RefBlockPositions(1, 1) ...
                                 RefBlockPositions(:, 2) - RefBlockPositions(1, 2) ...
                                 RefBlockPositions(:, 3) - RefBlockPositions(1, 3)];
            RefBlocks = [RefBlockPositions NeighboringBlockTypes(n, 1:size(RefBlockPositions, 1)).'];
            Temp = sum(NeighboringBlockTypes == repmat(NeighboringBlockTypes(n, :), TotalNumberOfBlocks, ...
                                                       1), 2);
            BlocksUnderTest = find(Temp == size(NeighboringBlockTypes, 2));
            for m = 1:length(BlocksUnderTest)
                if BlocksUnderTest(m) ~= n
                    Index = find(NeighboringBlocks(BlocksUnderTest(m), :) ~= 0);
                    BlockUnderTest = BlockArrayPositions(NeighboringBlocks(BlocksUnderTest(m), Index), :);
                    BlockUnderTest = [BlockUnderTest(:, 1) - BlockUnderTest(1, 1) ...
                                      BlockUnderTest(:, 2) - BlockUnderTest(1, 2) ...
                                      BlockUnderTest(:, 3) - BlockUnderTest(1, 3)];
                    BlockUnderTest = [BlockUnderTest ...
                                      NeighboringBlockTypes(BlocksUnderTest(m), 1:size(BlockUnderTest, 1)).'];
                    Index = ismember(single(BlockUnderTest), single(RefBlocks), 'rows');
                    ZeroIndex = find(Index == 0);
                    if ~isempty(ZeroIndex)
                        for p = 1:length(ZeroIndex)
                            DiffVec = [BlockUnderTest(ZeroIndex(p), 1) - RefBlocks(:, 1) ...
                                       BlockUnderTest(ZeroIndex(p), 2) - RefBlocks(:, 2) ...
                                       BlockUnderTest(ZeroIndex(p), 3) - RefBlocks(:, 3) ...
                                       BlockUnderTest(ZeroIndex(p), 4) - RefBlocks(:, 4)];
                            Index2 = find((DiffVec(:, 1).^2 + DiffVec(:, 2).^2 + ...
                                           DiffVec(:, 3).^2 + DiffVec(:, 4).^2) < 1e-20);
                            if Index2 == ZeroIndex(p)
                                Index(ZeroIndex(p)) = 1;
                            end
                        end
                    end
                    if isempty(find(Index == 0))
                        Equal = [Equal BlocksUnderTest(m)];
                    end
                end
            end
            if length(Equal) >= 1
                EqualBlocks(Count, 1:length(Equal) + 1) = [n Equal];
                Count = Count + 1;
            end
        end
    end
    CBFBlocks = setxor(1:TotalNumberOfBlocks, unique(EqualBlocks(:, 2:end)));
    CBFBlocks(find(CBFBlocks == 0)) = [];

    for n = 1:length(CBFBlocks)
        [Row, Column] = find(EqualBlocks == CBFBlocks(n));
        % Find among all equivalent (translating) CBFBlocks the central CBFBlock (for this central
        % CBFBlock the larger generating primary array will be constructed from the fully meshed array)
        if ~isempty(Row)
            EquivCBFBlocks = EqualBlocks(Row, find(EqualBlocks(Row, :) ~= 0));
            EquivCBFBlockPos = BlockArrayPositions(EquivCBFBlocks, :);
            CenterPos = sum(EquivCBFBlockPos, 1) / length(EquivCBFBlocks);
            DiffVec = [EquivCBFBlockPos(:, 1) - CenterPos(1) EquivCBFBlockPos(:, 2) - ...
                       CenterPos(2) EquivCBFBlockPos(:, 3) - CenterPos(3)];
            [Y, Index] = min(DiffVec(:, 1).^2 + DiffVec(:, 2).^2 + DiffVec(:, 3).^2);
            CBFBlocks(n) = EquivCBFBlocks(Index); % CBFBlock becomes most central lying CBFBlock
            [Row, Column] = find(EqualBlocks == CBFBlocks(n));
            Temp = EqualBlocks(Row, 1);
            EqualBlocks(Row, 1) = CBFBlocks(n);
            EqualBlocks(Row, Column) = Temp; % Change EqualBlocks, firts column are the (new) CBFBlocks
        end
    end

    PosDiffMatrix = zeros(TotalNumberOfBlocks, TotalNumberOfBlocks, 3);
    PosDiffMatrix(:, :, 1) = repmat(BlockArrayPositions(:, 1), 1, TotalNumberOfBlocks) - ...
        repmat(BlockArrayPositions(:, 1).', TotalNumberOfBlocks, 1);
    PosDiffMatrix(:, :, 2) = repmat(BlockArrayPositions(:, 2), 1, TotalNumberOfBlocks) - ...
        repmat(BlockArrayPositions(:, 2).', TotalNumberOfBlocks, 1);
    PosDiffMatrix(:, :, 3) = repmat(BlockArrayPositions(:, 3), 1, TotalNumberOfBlocks) - ...
        repmat(BlockArrayPositions(:, 3).', TotalNumberOfBlocks, 1);
    Index = [1:TotalNumberOfBlocks].';
    for n = 1:size(EqualBlocks, 1)
        Index2 = find(EqualBlocks(n, :) ~= 0);
        Index(EqualBlocks(n, Index2)) = EqualBlocks(n, 1);
    end
    PosDiffMatrix(:, :, 4) = repmat(Index, 1, TotalNumberOfBlocks);
    PosDiffMatrix(:, :, 5) = repmat(Index.', TotalNumberOfBlocks, 1);
    PosDiffMatrix = reshape(PosDiffMatrix, TotalNumberOfBlocks * TotalNumberOfBlocks, 5);
    if CBFM.UseSymmetryImpedanceMatrix
        % Compare also with opposite direction !!!!
        PosDiffMatrix = [PosDiffMatrix; -PosDiffMatrix(:, [1 2 3]) PosDiffMatrix(:, [5 4])];
        [A, Index1, Index2] = unique(single(PosDiffMatrix), 'rows');
        Index2 = reshape(Index2, size(Index2, 1) / 2, 2);
        [Index2, Index1] = sort(Index2, 2);
        [A, Index3, Index2] = unique(Index2, 'rows');
        % Used to transpose a reciprocal matrix block
        DirectionMatrix = triu(reshape((Index1(:, 1) == 1) * 2 - 1, TotalNumberOfBlocks, ...
                                       TotalNumberOfBlocks));
    else
        [A, Index1, Index2] = unique(single(PosDiffMatrix), 'rows');
        DirectionMatrix = triu(ones(TotalNumberOfBlocks, TotalNumberOfBlocks));
    end
    ZMoMSymmetryMatrix = triu(reshape(Index2, TotalNumberOfBlocks, TotalNumberOfBlocks));
    Blocks = unique(ZMoMSymmetryMatrix);
    Index = 1:max(Blocks);
    Index(Blocks(2:end)) = 1:length(Blocks) - 1;
    Index2 = find(ZMoMSymmetryMatrix ~= 0);
    ZMoMSymmetryMatrix(Index2) = Index(ZMoMSymmetryMatrix(Index2));

    % Build full array (all the blockpositions)
    if CBFM.RadiusGeneratingPrimaryCBFs | CBFM.RadiusGeneratingSecondaryCBFs
        NoOfBlocks = size(BlockArrayPositions, 1);
        CBFBlockList = zeros(NoOfBlocks, 1);
        for n = 1:NoOfBlocks
            Index = find(CBFBlocks == n);
            if isempty(Index)
                [Row, Column] = find(EqualBlocks == n);
                CBFBlockList(n) = find(CBFBlocks == EqualBlocks(Row, 1));
            else
                % Array which holds the idex of the CBFBlock (generating subarray) used for each array
                % position (BlockArrayPosition)
                CBFBlockList(n) = Index;
            end
        end
        if ~isempty(Array.SubarrayOffsetPositions) && ~Array.MLCBFM
            NoOfImages = size(Array.SubarrayOffsetPositions, 1);
            % Place identical image blocks surrounding the original array
            CBFBlockList = repmat(CBFBlockList, NoOfImages + 1, 1);
            MainBlockPos = BlockArrayPositions;
            for n = 1:NoOfImages
                BlockArrayPositions = [BlockArrayPositions; [MainBlockPos(:, 1) + ...
                                                             Array.SubarrayOffsetPositions(n, 1) ...
                                                             MainBlockPos(:, 2) + ...
                                                             Array.SubarrayOffsetPositions(n, 2) ...
                                                             MainBlockPos(:, 3) + ...
                                                             Array.SubarrayOffsetPositions(n, 3)]];
            end
        end
    end

    PrimaryBlocks = [];
    if CBFM.RadiusGeneratingPrimaryCBFs
        Tol = 1e-10;
        Radius_2 = CBFM.RadiusGeneratingPrimaryCBFs^2;
        for n = 1:length(CBFBlocks) % For each generating subarray (CBFBlocks)
            CBFBlock = CBFBlocks(n);
            RefPos = BlockArrayPositions(CBFBlock, :);
            DiffVec = [BlockArrayPositions(:, 1) - RefPos(1) BlockArrayPositions(:, 2) - ...
                       RefPos(2) BlockArrayPositions(:, 3) - RefPos(3)];
            Diff_2 = DiffVec(:, 1).^2 + DiffVec(:, 2).^2 + DiffVec(:, 3).^2;
            Index = find(Diff_2 < Radius_2 + Tol).';
            PrimaryBlocks(n, 1:length(Index)) = Index;
        end
    end

    SecondaryBlocks = [];
    if CBFM.RadiusGeneratingSecondaryCBFs
        Tol = 1e-10;
        Radius_2 = CBFM.RadiusGeneratingSecondaryCBFs^2;
        for n = 1:length(CBFBlocks) % For each generating subarray (CBFBlocks)
            CBFBlock = CBFBlocks(n);
            [Row, Column] = find(EqualBlocks == CBFBlock);
            if Row
                % Find equal subarrays (blocks) to the generating subarray (CBFBlock) (except zeros)
                BlockList = EqualBlocks(Row, find(EqualBlocks(Row, :) ~= 0));
            else
                BlockList = CBFBlock;
            end
            SecCBFBlock = [];
            for m = 1:length(BlockList) % For each equal subarray (translated CBFBlock)
                Block = BlockList(m);
                PosCBFBlock = BlockArrayPositions(Block, :);
                Diff_2 = (BlockArrayPositions(:, 1) - PosCBFBlock(1)).^2 + (BlockArrayPositions(:, 2) - ...
                                                                            PosCBFBlock(2)).^2 + (BlockArrayPositions(:, 3) - PosCBFBlock(3)).^2;
                % Find other block positions within radius of this translated subarray (CBFBlock)
                Neighbors = find(Diff_2 < Radius_2 + Tol);
                RelPos = [BlockArrayPositions(Neighbors, 1) - ...
                          PosCBFBlock(1) BlockArrayPositions(Neighbors, 2) - ...
                          PosCBFBlock(2) BlockArrayPositions(Neighbors, 3) - PosCBFBlock(3)];
                % Add neighboring rel. block positions and corresponding CBFBlocktypes to the list, for
                % this original generating subarray (CBFBlock)
                SecCBFBlock = [SecCBFBlock; RelPos CBFBlockList(Neighbors)];
            end
            SecCBFBlock = unique(round(SecCBFBlock / Tol) * Tol, 'rows'); % Remove redundant blocks
            SecondaryBlocks(n).BlockPosAndCBFBlockIndex = SecCBFBlock;
        end
    end

    if CBFM.RadiusGeneratingPrimaryCBFs | CBFM.RadiusGeneratingSecondaryCBFs
        BlockArrayPositions = BlockArrayPositions(1:NoOfBlocks, :);
    end

    cd(ProjectPath);
    cd([OutputDirName '/Temp']);
    save BlockAndPolygonData NeighboringBlockTypes NeighboringBlocks Polygons EqualBlocks ...
        BlockArrayPositions CBFBlocks ZMoMSymmetryMatrix DirectionMatrix PrimaryBlocks SecondaryBlocks;
    cd(ProjectPath);

    CBFM.EqualBlocks = EqualBlocks;
    CBFM.NeighboringBlocks = NeighboringBlocks;
    CBFM.TotalNumberOfBlocks = TotalNumberOfBlocks;
    CBFM.CBFBlocks = CBFBlocks;
    CBFM.PrimaryBlocks = PrimaryBlocks;
    CBFM.SecondaryBlocks = SecondaryBlocks;

    ZMoMSymmetryMatrixSubarrays = 1;
    rOffset = [];
    SubArrayCoupBlocks = [];
    SubarrayDirectionMatrix = [];
    NoOfSubarrays = 1;
    if Array.MLCBFM
        NoOfSubarrays = size(SubarrayOffsetPositions, 1);
        PosDiffMatrix = zeros(NoOfSubarrays, NoOfSubarrays, 3);
        PosDiffMatrix(:, :, 1) = repmat(SubarrayOffsetPositions(:, 1), 1, NoOfSubarrays) - ...
            repmat(SubarrayOffsetPositions(:, 1).', NoOfSubarrays, 1);
        PosDiffMatrix(:, :, 2) = repmat(SubarrayOffsetPositions(:, 2), 1, NoOfSubarrays) - ...
            repmat(SubarrayOffsetPositions(:, 2).', NoOfSubarrays, 1);
        PosDiffMatrix(:, :, 3) = repmat(SubarrayOffsetPositions(:, 3), 1, NoOfSubarrays) - ...
            repmat(SubarrayOffsetPositions(:, 3).', NoOfSubarrays, 1);
        PosDiffMatrix = reshape(PosDiffMatrix, NoOfSubarrays * NoOfSubarrays, 3);
        if CBFM.UseSymmetryImpedanceMatrix
            PosDiffMatrix = [PosDiffMatrix; -PosDiffMatrix]; % Compare also with opposite direction !!!!
            [A, Index1, Index2] = unique(single(PosDiffMatrix), 'rows');
            Index2 = reshape(Index2, size(Index2, 1) / 2, 2);
            [Index2, Index1] = sort(Index2, 2);
            [A, Index3, Index2] = unique(Index2, 'rows');
            % Used to transpose a reciprocal matrix block
            SubarrayDirectionMatrix = triu(reshape((Index1(:, 1) == 1) * 2 - 1, NoOfSubarrays, ...
                                                   NoOfSubarrays));
        else
            [A, Index1, Index2] = unique(single(PosDiffMatrix), 'rows');
            SubarrayDirectionMatrix = triu(ones(NoOfSubarrays, NoOfSubarrays));
        end
        ZMoMSymmetryMatrixSubarrays = triu(reshape(Index2, NoOfSubarrays, NoOfSubarrays));
        Blocks = unique(ZMoMSymmetryMatrixSubarrays);
        Index = 1:max(Blocks);
        Index(Blocks(2:end)) = 1:length(Blocks) - 1;
        Index2 = find(ZMoMSymmetryMatrixSubarrays ~= 0);
        ZMoMSymmetryMatrixSubarrays(Index2) = Index(ZMoMSymmetryMatrixSubarrays(Index2));
        NoSubArrayMoMBlocks = max(max(ZMoMSymmetryMatrixSubarrays));
        rOffset = zeros(NoSubArrayMoMBlocks, 3);
        SubArrayCoupBlocks = zeros(NoSubArrayMoMBlocks, 2);
        for n = 1:NoSubArrayMoMBlocks
            [Index1, Index2] = find(ZMoMSymmetryMatrixSubarrays == n);
            rOffset(n, :) = SubarrayOffsetPositions(Index1(1), :) - SubarrayOffsetPositions(Index2(1), :);
            SubArrayCoupBlocks(n, :) = [Index1(1) Index2(1)];
        end
    end
    cd(ProjectPath);
    cd([OutputDirName '/Temp']);
    save BlockAndPolygonData ZMoMSymmetryMatrixSubarrays rOffset SubArrayCoupBlocks ...
        SubarrayDirectionMatrix NoOfSubarrays -append;
    cd(ProjectPath);

    return
