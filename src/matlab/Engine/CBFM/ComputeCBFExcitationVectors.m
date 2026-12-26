function V_CBFs = ComputeCBFExcitationVectors(Vin, PW, Const, Array, CBFM, FreqCount)

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load('BlockAndPolygonData.mat', 'EqualBlocks', 'BlockArrayPositions', 'CBFBlocks');
    if ~isempty(Array.SubarrayOffsetPositions)
        cd(Const.ProjectPath);
        cd(Const.OutputDirName);
        load('MeshOfUnitBlock.mat', 'Geom', 'Mesh');
        cd(Const.ProjectPath);
        if Array.MLCBFM
            Vin = eye(size(Geom.Ports, 1));
            if Array.PWSDeltaTheta & Array.PWSDeltaPhi
                Theta = [-pi:Array.PWSDeltaTheta:pi - 1e-10];
                if ~mod(Array.PWSDeltaPhi, 2 * pi)
                    Phi = 0;
                else
                    Phi = [0:Array.PWSDeltaPhi:pi - 1e-10];
                end
                [Theta, Phi] = ndgrid(Theta, Phi);
                Theta = reshape(Theta, [size(Theta, 1) * size(Theta, 2) 1]);
                Phi = reshape(Phi, [size(Phi, 1) * size(Phi, 2) 1]);
                switch num2str(Array.Polarizations)
                    case num2str([1 0])
                        PW = [repmat([1 0], size(Theta, 1), 1) Theta Phi];
                    case num2str([0 1])
                        PW = [repmat([0 1], size(Theta, 1), 1) Theta Phi];
                    otherwise
                        PW = [repmat([1 0], size(Theta, 1), 1) Theta Phi; ...
                              repmat([0 1], size(Theta, 1), 1) Theta Phi];
                end
            else
                PW = [];
            end
        end
    else
        cd(Const.ProjectPath);
        cd(Const.OutputDirName);
        load('MeshOfEntireStructure.mat', 'Geom', 'Mesh');
        cd(Const.ProjectPath);
    end

    Display(Const, 'Computing the full set of excitation vectors...');
    VTemp = ComputeExcitationVectors(Geom, Mesh, Vin, PW, Const, FreqCount);

    Display(Const, 'Computing the reduced set of excitation vectors...');
    V_CBFs.RWGPortIndex = VTemp.RWGPortIndex;

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load(['BlkDiagCBFsFreqNo' num2str(FreqCount) '.mat'], 'BlkDiagCBFs', 'RWGIndexListCBFs');
    cd(Const.ProjectPath);

    clear Geom Mesh;
    if isfield(VTemp, 'Transmit')
        if ~isempty(VTemp.Transmit)
            V_CBFs.Transmit = BlkDiagCBFs.' * VTemp.Transmit(RWGIndexListCBFs, :);
            % V_CBFs.Transmit=BlkDiagCBFs'*VTemp.Transmit(RWGIndexListCBFs,:);
        end
    end
    if isfield(VTemp, 'Yant')
        if ~isempty(VTemp.Yant)
            % The port excitation matrix is sparse. Transpose the basis once,
            % without conjugation, and project every port in one sparse product.
            portRHS = VTemp.Yant(RWGIndexListCBFs, :);
            V_CBFs.Yant = BlkDiagCBFs.' * portRHS;
        end
    end
    if isfield(VTemp, 'Receive')
        if ~isempty(VTemp.Receive)
            V_CBFs.Receive = BlkDiagCBFs.' * VTemp.Receive(RWGIndexListCBFs, :);
            % V_CBFs.Receive=BlkDiagCBFs'*VTemp.Receive(RWGIndexListCBFs,:);
        end
    end

    return
