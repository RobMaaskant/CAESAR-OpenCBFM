function J = GetCurCentroids(Geom, Mesh, Const, I, CBFM, MLCBFM, FreqCount)

    x = Geom.x;
    y = Geom.y;
    z = Geom.z;
    rc = Mesh.rc;
    A = Mesh.A;
    RWG = Mesh.RWG;
    l = Mesh.l;
    NumberOfRWG = size(RWG, 1);
    if MLCBFM
        FileName = ['EngineDataFreqNo' num2str(FreqCount) '.mat'];
        cd(Const.ProjectPath);
        cd(Const.OutputDirName);
        load(FileName, 'Array');
        cd(Const.ProjectPath);
    end

    clear Geom Mesh;

    % === Transmit cases ===
    if ~isempty(intersect(Const.Freq(FreqCount), Const.FreqCurrentPlots))
        if Const.CBFMethod
            NumberOfExcitations = size(CBFM.ExcitationField.Vin, 1);
            if NumberOfExcitations
                if MLCBFM
                    NoOfSubarrays = size(Array.SubarrayOffsetPositions, 1) + 1;
                    cd(Const.ProjectPath);
                    cd([Const.OutputDirName '/Temp']);
                    load('CBFsSubarray.mat', 'J_CBFs');
                    load(['BlkDiagCBFsFreqNo' num2str(FreqCount) '.mat'], 'BlkDiagCBFs', ...
                         'RWGIndexListCBFs');
                    cd(Const.ProjectPath);
                    BlkDiagCBFs2 = sparse([]);
                    for n = 1:NoOfSubarrays
                        [p1, m1] = size(BlkDiagCBFs2);
                        [p2, m2] = size(J_CBFs);
                        BlkDiagCBFs2 = [BlkDiagCBFs2 sparse(p1, m2); sparse(p2, m1) J_CBFs];
                    end
                    clear J_CBFs;
                    I.Transmit = BlkDiagCBFs2 * I.Transmit;
                    clear BlkDiagCBFs2;
                    Temp = sparse([]);
                    RWGIndListCBFs = RWGIndexListCBFs;
                    for n = 1:NoOfSubarrays
                        [p1, m1] = size(Temp);
                        [p2, m2] = size(BlkDiagCBFs);
                        Temp = [Temp sparse(p1, m2); sparse(p2, m1) BlkDiagCBFs];
                        if n > 1
                            RWGIndexListCBFs = [RWGIndexListCBFs; RWGIndListCBFs + NumberOfRWG / ...
                                                NoOfSubarrays * (n - 1)];
                        end
                    end
                    BlkDiagCBFs = Temp;
                    clear Temp;
                else
                    cd(Const.ProjectPath);
                    cd([Const.OutputDirName '/Temp']);
                    load(['BlkDiagCBFsFreqNo' num2str(FreqCount) '.mat'], 'BlkDiagCBFs', ...
                         'RWGIndexListCBFs');
                    cd(Const.ProjectPath);
                end
                Jvec = BlkDiagCBFs * I.Transmit;
                clear BlkDiagCBFs;
                JTemp = zeros(NumberOfRWG, NumberOfExcitations);
                for n = 1:size(RWGIndexListCBFs, 1)
                    JTemp(RWGIndexListCBFs(n), :) = JTemp(RWGIndexListCBFs(n), :) + Jvec(n, :);
                end

                Jvec = JTemp;
                clear JTemp;
            end
        else
            Jvec = I.Transmit;
            NumberOfExcitations = size(Jvec, 2);
        end
        I.Transmit = [];
        J.Transmit = [];
        if NumberOfExcitations
            J.Transmit = zeros(size(rc, 1), 3, NumberOfExcitations);
            RhoPlus = rc(RWG(:, 5), :) - [x(RWG(:, 1)) y(RWG(:, 1)) z(RWG(:, 1))];
            RhoMinus = [x(RWG(:, 3)) y(RWG(:, 3)) z(RWG(:, 3))] - rc(RWG(:, 6), :);
            APlus = A(RWG(:, 5));
            Aminus = A(RWG(:, 6));
            for m = 1:NumberOfExcitations
                for n = 1:NumberOfRWG
                    J.Transmit(RWG(n, 5), :, m) = J.Transmit(RWG(n, 5), :, m) + l(n) / (2 * APlus(n)) * ...
                        (RhoPlus(n, :) * Jvec(n, m));
                    J.Transmit(RWG(n, 6), :, m) = J.Transmit(RWG(n, 6), :, m) + l(n) / (2 * Aminus(n)) * ...
                        (RhoMinus(n, :) * Jvec(n, m));
                end
            end
        end

        % === Receive cases ===
        if Const.CBFMethod
            NumberOfExcitations = size(CBFM.ExcitationField.PW, 1);
            if NumberOfExcitations
                if MLCBFM
                    NoOfSubarrays = size(Array.SubarrayOffsetPositions, 1) + 1;
                    cd(Const.ProjectPath);
                    cd([Const.OutputDirName '/Temp']);
                    load('CBFsSubarray.mat', 'J_CBFs');
                    load(['BlkDiagCBFsFreqNo' num2str(FreqCount) '.mat'], 'BlkDiagCBFs', ...
                         'RWGIndexListCBFs');
                    cd(Const.ProjectPath);
                    BlkDiagCBFs2 = sparse([]);
                    for n = 1:NoOfSubarrays
                        [p1, m1] = size(BlkDiagCBFs2);
                        [p2, m2] = size(J_CBFs);
                        BlkDiagCBFs2 = [BlkDiagCBFs2 sparse(p1, m2); sparse(p2, m1) J_CBFs];
                    end
                    clear J_CBFs;
                    I.Receive = BlkDiagCBFs2 * I.Receive;
                    clear BlkDiagCBFs2;
                    Temp = sparse([]);
                    RWGIndListCBFs = RWGIndexListCBFs;
                    for n = 1:NoOfSubarrays
                        [p1, m1] = size(Temp);
                        [p2, m2] = size(BlkDiagCBFs);
                        Temp = [Temp sparse(p1, m2); sparse(p2, m1) BlkDiagCBFs];
                        if n > 1
                            RWGIndexListCBFs = [RWGIndexListCBFs; RWGIndListCBFs + NumberOfRWG / ...
                                                NoOfSubarrays * (n - 1)];
                        end
                    end
                    BlkDiagCBFs = Temp;
                    clear Temp;
                else
                    cd(Const.ProjectPath);
                    cd([Const.OutputDirName '/Temp']);
                    load(['BlkDiagCBFsFreqNo' num2str(FreqCount) '.mat'], 'BlkDiagCBFs', ...
                         'RWGIndexListCBFs');
                    cd(Const.ProjectPath);
                end
                Jvec = BlkDiagCBFs * I.Receive;
                clear BlkDiagCBFs;
                JTemp = zeros(NumberOfRWG, NumberOfExcitations);
                for n = 1:size(RWGIndexListCBFs, 1)
                    JTemp(RWGIndexListCBFs(n), :) = JTemp(RWGIndexListCBFs(n), :) + Jvec(n, :);
                end
                Jvec = JTemp;
                clear JTemp;
            end
        else
            Jvec = I.Receive;
            NumberOfExcitations = size(Jvec, 2);
        end
        I.Receive = [];
        J.Receive = [];
        if NumberOfExcitations
            J.Receive = zeros(size(rc, 1), 3, NumberOfExcitations);
            RhoPlus = rc(RWG(:, 5), :) - [x(RWG(:, 1)) y(RWG(:, 1)) z(RWG(:, 1))];
            RhoMinus = [x(RWG(:, 3)) y(RWG(:, 3)) z(RWG(:, 3))] - rc(RWG(:, 6), :);
            APlus = A(RWG(:, 5));
            Aminus = A(RWG(:, 6));
            for m = 1:NumberOfExcitations
                for n = 1:NumberOfRWG
                    J.Receive(RWG(n, 5), :, m) = J.Receive(RWG(n, 5), :, m) + l(n) / (2 * APlus(n)) * ...
                        (RhoPlus(n, :) * Jvec(n, m));
                    J.Receive(RWG(n, 6), :, m) = J.Receive(RWG(n, 6), :, m) + l(n) / (2 * Aminus(n)) * ...
                        (RhoMinus(n, :) * Jvec(n, m));
                end
            end
        end
    end

    return
