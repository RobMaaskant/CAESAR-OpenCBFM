function Field = SuperposOfCBFPatterns(Const, CBFM, I, Zant, FreqCount)

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load('BlockAndPolygonData.mat', 'EqualBlocks', 'BlockArrayPositions', 'CBFBlocks');
    load('FarFieldCBFsBlock1.mat', 'FieldCBFs');
    cd(Const.ProjectPath);
    cd(Const.OutputDirName);
    load('MeshOfEntireStructure', 'Array');
    cd(Const.ProjectPath);

    k = Const.k(FreqCount);
    NumberOfBlocks = size(BlockArrayPositions, 1);
    NumberOfExcitations = size(I.Transmit, 2);
    V_in = CBFM.ExcitationField.Vin;

    if Array.MLCBFM
        MLCBFM = true;
        rOffset2 = [0 0 0; Array.SubarrayOffsetPositions];
        NoOfSubarrays = size(rOffset2, 1);
        cd(Const.ProjectPath);
        cd([Const.OutputDirName '/Temp']);
        load('CBFsSubarray.mat', 'J_CBFs');
        load(['BlkDiagCBFsFreqNo' num2str(FreqCount) '.mat'], 'BlkDiagCBFs', 'RWGIndexListCBFs');
        cd(Const.ProjectPath);
        BlkDiagCBFs2 = sparse([]);
        for n = 1:NoOfSubarrays
            [p1, m1] = size(BlkDiagCBFs2);
            [p2, m2] = size(J_CBFs);
            BlkDiagCBFs2 = [BlkDiagCBFs2 sparse(p1, m2); sparse(p2, m1) J_CBFs];
        end
        clear J_CBFs;
        I.Transmit = BlkDiagCBFs2 * I.Transmit;
    else
        MLCBFM = false;
        rOffset2 = [0 0 0];
        NoOfSubarrays = 1;
    end
    clear Array;
    ThetaColumn = reshape(FieldCBFs.THETA, size(FieldCBFs.THETA, 1) * size(FieldCBFs.THETA, 2), 1);
    PhiColumn = reshape(FieldCBFs.PHI, size(FieldCBFs.PHI, 1) * size(FieldCBFs.PHI, 2), 1);
    ObservationDirFarField = [cos(PhiColumn) .* sin(ThetaColumn) ...
                              sin(PhiColumn) .* sin(ThetaColumn) cos(ThetaColumn)];
    NumberOfObservationDir = size(ObservationDirFarField, 1);

    Yant = inv(Zant);
    NumberOfPorts = size(Yant, 1);

    for n = 1:NumberOfExcitations
        E_Array = 0;
        H_Array = 0;
        CBFCounter = 0;
        for m = 1:NumberOfBlocks
            E = 0;
            H = 0;
            [Row, Column] = find(EqualBlocks == m);
            if isempty(Row)
                BlockNo = find(m == CBFBlocks);
                rOffset = [0 0 0];
            else
                BlockNo = find(EqualBlocks(Row, 1) == CBFBlocks);
                rOffset = BlockArrayPositions(m, :) - BlockArrayPositions(EqualBlocks(Row, 1), :);
            end
            cd(Const.ProjectPath);
            cd([Const.OutputDirName '/Temp']);
            load(['FarFieldCBFsBlock' num2str(BlockNo) '.mat'], 'FieldCBFs');
            cd(Const.ProjectPath);
            NoOfCBFs = size(FieldCBFs.E, 4);
            FieldCBFs.E = reshape(FieldCBFs.E, [NumberOfObservationDir 3 NoOfCBFs]);
            FieldCBFs.H = reshape(FieldCBFs.H, [NumberOfObservationDir 3 NoOfCBFs]);
            for p = 1:NoOfCBFs
                CBFCounter = CBFCounter + 1;
                E = E + FieldCBFs.E(:, :, p) * I.Transmit(CBFCounter, n);
                H = H + FieldCBFs.H(:, :, p) * I.Transmit(CBFCounter, n);
            end
            BlockOffset = repmat(rOffset, NumberOfObservationDir, 1);
            PhaseFactor = exp(j * k * sum(ObservationDirFarField .* BlockOffset, 2));
            E_Array = E_Array + [E(:, 1) .* PhaseFactor E(:, 2) .* PhaseFactor E(:, 3) .* PhaseFactor];
            H_Array = H_Array + [H(:, 1) .* PhaseFactor H(:, 2) .* PhaseFactor H(:, 3) .* PhaseFactor];
        end
        Field.E(:, :, :, n) = reshape(E_Array, [size(FieldCBFs.THETA) 3]);
        Field.H(:, :, :, n) = reshape(H_Array, [size(FieldCBFs.THETA) 3]);
        Pin = 0;
        Vin = V_in(n, :);
        for p = 1:NumberOfPorts
            Pin = Pin + 0.5 * real(Vin(p) * conj(Vin * Yant(p, :).'));
        end
        Field.GainNormFactor(n) = sqrt(60 * Pin);
    end
    Field.THETA = FieldCBFs.THETA;
    Field.PHI = FieldCBFs.PHI;

    return
