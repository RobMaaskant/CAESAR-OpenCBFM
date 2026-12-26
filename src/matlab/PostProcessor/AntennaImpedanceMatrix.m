function Zant = AntennaImpedanceMatrix(V, I, Const, Mesh, Array, FreqCount)

    l = Mesh.l;
    NumberOfRWG = size(Mesh.RWG, 1);
    if isfield(Mesh, 'ConnectionRWGs')
        NumberOfConnRWGs = length(Mesh.ConnectionRWGs);
    else
        NumberOfConnRWGs = 0;
    end
    clear Mesh;
    NumberOfPorts = size(V.Yant, 2);
    RWGPortIndex = V.RWGPortIndex;
    if Const.CBFMethod
        if Array.MLCBFM
            NoOfSubarrays = size(Array.SubarrayOffsetPositions, 1) + 1;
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
            I.Yant = BlkDiagCBFs2 * I.Yant;
            clear BlkDiagCBFs2;
            Temp = sparse([]);
            RWGIndListCBFs = RWGIndexListCBFs;
            for n = 1:NoOfSubarrays
                [p1, m1] = size(Temp);
                [p2, m2] = size(BlkDiagCBFs);
                Temp = [Temp sparse(p1, m2); sparse(p2, m1) BlkDiagCBFs];
                if n > 1
                    RWGIndexListCBFs = [RWGIndexListCBFs; RWGIndListCBFs + NumberOfRWG / NoOfSubarrays * ...
                                        (n - 1)];
                end
            end
            BlkDiagCBFs = Temp;
            clear Temp;

        else
            cd(Const.ProjectPath);
            cd([Const.OutputDirName '/Temp']);
            load(['BlkDiagCBFsFreqNo' num2str(FreqCount) '.mat'], 'BlkDiagCBFs', 'RWGIndexListCBFs');
            cd(Const.ProjectPath);
            if NumberOfConnRWGs
                I.Yant(end - NumberOfConnRWGs + 1:end, :) = []; % No ports on connection RWGs
            end

        end
        % A shared edge may occur in multiple blocks. Evaluate only rows that
        % support ports, then sum all contributions to each physical edge.
        edges = RWGIndexListCBFs(:);
        portEdges = RWGPortIndex(:);
        active = ismember(edges, portEdges);
        sample = BlkDiagCBFs(active, :) * I.Yant;
        selector = sparse(edges(active), 1:nnz(active), 1, NumberOfRWG, nnz(active));
        Yant = (selector(portEdges, :) * sample) .* reshape(l(portEdges), [], 1);

    else
        Yant = I.Yant(RWGPortIndex, :) .* repmat(l(RWGPortIndex), 1, NumberOfPorts);
    end

    Zant = inv(Yant);

    return
