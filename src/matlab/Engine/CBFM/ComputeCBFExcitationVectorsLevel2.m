function V_CBFs = ComputeCBFExcitationVectorsLevel2(Vin, PW, Const, Array, CBFM, FreqCount)

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load('BlockAndPolygonData.mat', 'EqualBlocks', 'BlockArrayPositions', 'CBFBlocks');
    load('CBFsSubarray.mat', 'J_CBFs');
    cd(Const.ProjectPath);
    cd(Const.OutputDirName);
    load('MeshOfEntireStructure.mat', 'Geom', 'Mesh');
    cd(Const.ProjectPath);

    Display(Const, 'Computing the full set of excitation vectors...');
    VTemp = ComputeExcitationVectors(Geom, Mesh, Vin, PW, Const, FreqCount);

    Display(Const, 'Computing the reduced set of excitation vectors...');
    V_CBFs.RWGPortIndex = VTemp.RWGPortIndex;

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load(['BlkDiagCBFsFreqNo' num2str(FreqCount) '.mat'], 'BlkDiagCBFs', 'RWGIndexListCBFs');
    cd(Const.ProjectPath);

    clear Geom Mesh;
    NoOfSubarrays = size(Array.SubarrayOffsetPositions, 1) + 1;
    NoOfSubarrayCBFs = size(J_CBFs, 2);
    NoOfSubarrayRWGs = max(RWGIndexListCBFs);
    V_CBFs.Transmit = zeros(NoOfSubarrayCBFs * NoOfSubarrays, size(VTemp.Transmit, 2));
    V_CBFs.Yant = zeros(NoOfSubarrayCBFs * NoOfSubarrays, size(VTemp.Yant, 2));
    V_CBFs.Receive = zeros(NoOfSubarrayCBFs * NoOfSubarrays, size(VTemp.Receive, 2));
    J_CBFs2 = J_CBFs.' * BlkDiagCBFs.';
    for m = 1:NoOfSubarrays
        if isfield(VTemp, 'Transmit')
            if ~isempty(VTemp.Transmit)
                V_CBFs.Transmit(NoOfSubarrayCBFs * (m - 1) + 1:NoOfSubarrayCBFs * m, :) = J_CBFs2 * ...
                    VTemp.Transmit(RWGIndexListCBFs + NoOfSubarrayRWGs * (m - 1), :);
            end
        end
        if isfield(VTemp, 'Yant')
            if ~isempty(VTemp.Yant)
                for n = 1:size(VTemp.Yant, 2) % Loop here, because of memory problems
                    V_CBFs.Yant(NoOfSubarrayCBFs * (m - 1) + 1:NoOfSubarrayCBFs * m, n) = J_CBFs2 * ...
                        VTemp.Yant(RWGIndexListCBFs + NoOfSubarrayRWGs * (m - 1), n);
                end
            end
        end
        if isfield(VTemp, 'Receive')
            if ~isempty(VTemp.Receive)
                V_CBFs.Receive(NoOfSubarrayCBFs * (m - 1) + 1:NoOfSubarrayCBFs * m, :) = J_CBFs2 * ...
                    VTemp.Receive(RWGIndexListCBFs + NoOfSubarrayRWGs * (m - 1), :);
            end
        end
    end

    return
