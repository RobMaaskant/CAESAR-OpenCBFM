function [packed, blocks] = BuildMoMBlocksCBFM(Const, FreqCount, UseSymmetryReducedMoMMatrix, TolACA, SetMinACABlockDist, ...
                                               ScanAngle, CompressBlocks)

    packed = [];
    blocks = {};
    cd(Const.ProjectPath);
    cd(Const.OutputDirName);
    load('MeshOfEntireStructure.mat', 'Array');
    cd(Const.ProjectPath);
    if Array.MLCBFM
        ImageOffsetPositions = [];
    else
        ImageOffsetPositions = Array.SubarrayOffsetPositions;
    end
    if ~isempty(ImageOffsetPositions)
        cd(Const.ProjectPath);
        cd(Const.OutputDirName);
        load('MeshOfUnitBlock.mat', 'Mesh');
        cd(Const.ProjectPath);
        NoOfUnitCellRWGs = uint32(size(Mesh.RWG, 1));
    else
        NoOfUnitCellRWGs = uint32(1.0);
    end

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load('BlockAndPolygonData.mat', 'ZMoMSymmetryMatrix', 'CBFBlocks', 'EqualBlocks', ...
         'BlockArrayPositions', 'NoOfSubarrays');
    cd(Const.ProjectPath);
    cd(Const.OutputDirName);
    load('MeshOfEntireStructure.mat', 'Geom', 'Mesh');
    cd(Const.ProjectPath);

    RadiationEfficiency = false;

    NoOfBlocks = size(BlockArrayPositions, 1);
    Display(Const, ' ');
    Display(Const, ['Mapping of the unique groups of CBFs onto the ' num2str(NoOfBlocks) ' blocks within the array lattice...']);
    Nodes = [Geom.x Geom.y Geom.z];
    basisBlocks = cell(NoOfBlocks, 1);
    indexBlocks = cell(NoOfBlocks, 1);
    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    % Read each unique basis once. Translations affect only the RWG map.
    basis = cell(numel(CBFBlocks), 1);
    maps = cell(size(basis));
    types = zeros(NoOfBlocks, 1);
    for id = 1:numel(basis)
        input = load(sprintf('CBFsBlock%d.mat', id), 'J_CBFs', 'GlobalRWGIndex');
        basis{id} = full(input.J_CBFs);
        maps{id} = input.GlobalRWGIndex;
    end
    for BlockNo = 1:NoOfBlocks
        representative = BlockNo;
        if ~ismember(BlockNo, CBFBlocks)
            [row, ~] = find(EqualBlocks == BlockNo, 1);
            representative = EqualBlocks(row, 1);
        end
        id = find(CBFBlocks == representative, 1);
        types(BlockNo) = id;
        J_CBFs = basis{id};
        GlobalRWGIndex = maps{id};
        if representative ~= BlockNo
            offset = BlockArrayPositions(BlockNo, :) - BlockArrayPositions(representative, :);
            if isfield(Const, 'RamAssembly') && Const.RamAssembly
                GlobalRWGIndex = tsa112Map(GlobalRWGIndex, offset, Mesh, Nodes);
            else
                GlobalRWGIndex = MappingOfRWGIndicesOnMesh(GlobalRWGIndex, offset, Mesh.RWG, Nodes);
            end
        end
        assert(size(J_CBFs, 1) == numel(GlobalRWGIndex), 'RWG map size mismatch.');
        validateattributes(GlobalRWGIndex, {'numeric'}, {'integer', 'positive', '<=', size(Mesh.RWG, 1)});
        basisBlocks{BlockNo} = sparse(J_CBFs);
        indexBlocks{BlockNo} = GlobalRWGIndex(:);
        MappedCBFs.Block(BlockNo).RWGs = GlobalRWGIndex;
    end
    % Level two reuses the first subarray basis at every translated location.
    count = NoOfBlocks;
    if Array.MLCBFM
        count = NoOfBlocks / NoOfSubarrays;
        assert(count == fix(count), 'Unequal subarray sizes.');
    end
    BlkDiagCBFs = blkdiag(basisBlocks{1:count});
    RWGIndexListCBFs = vertcat(indexBlocks{1:count});
    clear basisBlocks;
    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    save(['BlkDiagCBFsFreqNo' num2str(FreqCount) '.mat'], 'BlkDiagCBFs', 'RWGIndexListCBFs');
    save('BlockAndPolygonData.mat', 'MappedCBFs', '-append');
    cd(Const.ProjectPath);

    TotalNumberOfUpperImpedanceBlocks = max(max(ZMoMSymmetryMatrix));
    Display(Const, ' ');
    if UseSymmetryReducedMoMMatrix
        TotNoOfMoMBlocks = TotalNumberOfUpperImpedanceBlocks;
        Display(Const, ['Filling ' num2str(TotNoOfMoMBlocks)...
                        ' mutual MoM impedance blocks that are needed to construct the full upper triangular (reduced) system matrix,']);
        TotNoOfMoMBlocks = uint32(TotNoOfMoMBlocks);
    else
        TotNoOfMoMBlocks = TotalNumberOfUpperImpedanceBlocks * 2 - length(unique(diag(ZMoMSymmetryMatrix)));
        Display(Const, ['Filling ' num2str(TotNoOfMoMBlocks)...
                        ' mutual MoM impedance blocks that are needed to construct the full (reduced) system matrix,']);
        TotNoOfMoMBlocks = uint32(TotNoOfMoMBlocks);
    end
    Display(Const, ['This will be performed for ' num2str(Const.Freq(FreqCount) / 1e9) ' GHz...']);

    % Transfer the geometry and interaction plan in one MAT file.
    BlockPlan = makeBlockPlan(ZMoMSymmetryMatrix, BlockArrayPositions, types, basis, ...
                              indexBlocks, Const.k(FreqCount), SetMinACABlockDist, TolACA);
    if isfield(Const, 'RamAssembly') && Const.RamAssembly
        assert(UseSymmetryReducedMoMMatrix && ~Array.MLCBFM && isempty(ImageOffsetPositions));
        packed = tsa112Reduced(Const, BlockPlan, BlockArrayPositions, ZMoMSymmetryMatrix);
        return
    end
    % For a scanned array the worker returns both directions independently.
    buffer = [];
    if nargout == 2
        [BlockPlan, buffer] = openBlockBuffer(BlockPlan, ~UseSymmetryReducedMoMMatrix);
    end
    if ~isempty(buffer)
        release = onCleanup(@() buffer.Dispose());
        Display(Const, 'Transferring reduced impedance blocks in shared memory.');
    else
        Display(Const, 'Transferring reduced impedance blocks in file pages.');
    end
    PageSize = double(BlockPlan.PageSize);
    Freq = Const.Freq(FreqCount);
    Mur = Const.Mur;
    Epsr = Const.Epsilonr;
    InfGND = Const.InfGndPlane;
    Zs = ComputeSurfaceImpedance(Const, Mesh, FreqCount);
    Tris = uint32(Mesh.tri);
    RWGs = uint32(Mesh.RWG);
    CBFMethod = true;
    MLCBFM = Array.MLCBFM;
    NoOfUpperTriMoMBlocks = uint32(TotalNumberOfUpperImpedanceBlocks);
    work = fullfile(Const.ProjectPath, Const.OutputDirName, 'Temp');
    save(fullfile(work, 'BlockAndPolygonData.mat'), 'PageSize', '-append');
    save(fullfile(work, 'SimData.mat'), 'Freq', 'Mur', 'Epsr', 'InfGND', 'Zs', ...
         'RadiationEfficiency', 'Nodes', 'Tris', 'RWGs', 'UseSymmetryReducedMoMMatrix', ...
         'TotNoOfMoMBlocks', 'CBFMethod', 'MLCBFM', 'NoOfUpperTriMoMBlocks', ...
         'CompressBlocks', 'ImageOffsetPositions', 'ScanAngle', 'NoOfUnitCellRWGs', 'BlockPlan');
    clear Geom Mesh basis indexBlocks BlkDiagCBFs;
    BlockPlan.Indices = {};
    cd(work);
    runNative('buildmomblock', 'SimData.mat', Const);
    if ~isempty(buffer)
        blocks = readBlockBuffer(buffer, BlockPlan);
    end
    delete('SimData.mat');
    cd(Const.ProjectPath);
