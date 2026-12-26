function RunEMSimulator(Const, CBFM, ExcitationField, Array)

    t = clock;
    Pacc = [];
    Pdiss = [];
    if isempty(Array.ScanAngle)
        % If perturbation method is employed and scan angle is empty, then inform user and set it to [0
        % 0]
        if ~isempty(Array.SubarrayOffsetPositions) && ~Array.MLCBFM
            Display(Const, ' ');
            Display(Const, 'Warning: input variable "Array.ScanAngle" set to [0 0]');
            Display(Const, ' ');
        end
        Array.ScanAngle = [0 0];
    end
    if Const.RunEngine
        if Const.RadiationEfficiency && isempty(Const.MetalProperties)
            Display(Const, ' ');
            Display(Const, 'Warning: no radiation efficiency computed for PEC materials');
            Display(Const, ' ');
            Const.RadiationEfficiency = false;
        end
        if ~isempty(Const.MetalProperties) && (Const.CBFMethod || ~isempty(Array.SubarrayOffsetPositions))
            Display(Const, ' ');
            Display(Const, 'Warning: only PEC materials will be employed, use a plain MoM instead');
            Display(Const, ' ');
            Const.MetalProperties = [];
            Const.RadiationEfficiency = false;
        end
        if Const.GaussianElimination && Const.DisplayConditionNumber
            Display(Const, ' ');
            Display(Const, 'Warning: no condition number available when solved through Gaussian elimination');
            Display(Const, ' ');
        end
        if ~Array.MLCBFM && ~isempty(Array.SubarrayOffsetPositions) && Const.FarField
            Display(Const, ' ');
            Display(Const, 'Warning: no pattern computations possible for the perturbation approach. This option will be disabled');
            Display(Const, ' ');
            Const.FarField = false;
        end
        if Const.NearField && (Const.CBFMethod || ~isempty(Array.SubarrayOffsetPositions))
            Display(Const, ' ');
            Display(Const, ['Warning: no near-field computations possible, use a plain MoM instead. This option will be disabled']);
            Display(Const, ' ');
            Const.NearField = false;
        end
        for FreqCount = 1:length(Const.Freq)
            Display(Const, ' ');
            if Const.CBFMethod
                cd(Const.ProjectPath);
                cd([Const.OutputDirName '/Temp']);
                load('BlockAndPolygonData.mat', 'NeighboringBlocks', 'EqualBlocks', 'CBFBlocks');
                cd(Const.ProjectPath);
                Display(Const, ' ');
                Display(Const, ['Preparing ' num2str(length(CBFBlocks))...
                                ' unique blocks for generating primary Characteristic Basis Functions (CBFs)...']);
                for BlockNo = 1:length(CBFBlocks)
                    % Generate Primary CBFs
                    recover = isfield(Const, 'StationCheckpoint') && Const.StationCheckpoint ...
                        && isscalar(Const.Freq) && ~CBFM.RadiusGeneratingSecondaryCBFs;
                    if recover && stationCheckpoint('valid', Const.ProjectPath, BlockNo)
                        Display(Const, sprintf('Reusing verified CBF block %d.', BlockNo));
                        continue
                    end
                    [J_CBFs, GeomBlock, MeshBlock, GlobalRWGIndex] = GenerateCBFs(FreqCount, BlockNo, ...
                                                                                  CBFM, Const, CBFBlocks, ExcitationField);
                    cd(Const.ProjectPath);
                    cd([Const.OutputDirName '/Temp']);
                    name = sprintf('CBFsBlock%d.mat', BlockNo);
                    if recover
                        save('primary.pending.mat', 'J_CBFs', 'GlobalRWGIndex', 'GeomBlock', 'MeshBlock');
                        movefile('primary.pending.mat', name, 'f');
                        stationCheckpoint('commit', Const.ProjectPath, BlockNo);
                        stationCheckpoint('memory', Const.ProjectPath, sprintf('MATLAB block %d', BlockNo));
                        Display(Const, sprintf('Checkpointed CBF block %d.', BlockNo));
                    else
                        save(name, 'J_CBFs', 'GlobalRWGIndex', 'GeomBlock', 'MeshBlock');
                    end
                    cd(Const.ProjectPath);
                end
                if CBFM.RadiusGeneratingSecondaryCBFs
                    Display(Const, ' ');
                    Display(Const, 'Generating secondary CBFs...');
                    for BlockNo = 1:length(CBFBlocks)
                        Display(Const, ['Block ' num2str(BlockNo) '/' num2str(length(CBFBlocks)) '...']);
                        JSec(BlockNo).J_CBFs = GenerateSecondaryCBFs(FreqCount, BlockNo, CBFM, Const); % Generate Secondary CBFs and add to primaries
                    end
                    cd(Const.ProjectPath);
                    cd([Const.OutputDirName '/Temp']);
                    for BlockNo = 1:length(CBFBlocks)
                        J_CBFs = JSec(BlockNo).J_CBFs;
                        save(['CBFsBlock' num2str(BlockNo) '.mat'], 'J_CBFs', '-append');
                    end
                    cd(Const.ProjectPath);
                    clear JSec;
                end
                if Const.FarField && (isempty(Array.SubarrayOffsetPositions) || Array.MLCBFM)
                    for BlockNo = 1:length(CBFBlocks)
                        cd(Const.ProjectPath);
                        cd([Const.OutputDirName '/Temp']);
                        load(['CBFsBlock' num2str(BlockNo) '.mat'], 'J_CBFs', 'GeomBlock', 'MeshBlock');
                        cd(Const.ProjectPath);
                        FieldCBFs = FarFieldCBFs(Const, GeomBlock, MeshBlock, CBFM, J_CBFs, FreqCount, ...
                                                 BlockNo);
                        cd(Const.ProjectPath);
                        cd([Const.OutputDirName '/Temp']);
                        save(['FarFieldCBFsBlock' num2str(BlockNo) '.mat'], 'FieldCBFs');
                        cd(Const.ProjectPath);
                        clear Field;
                    end
                end
                % Active ZBlock is not symmetrical for off-broadside scans, so no symmetry should be
                % used
                if (~isempty(Array.SubarrayOffsetPositions) && (sum(Array.ScanAngle == [0 0], ...
                                                                    2) ~= 2)) && (~Array.MLCBFM)
                    [~, blocks] = BuildMoMBlocksCBFM(Const, FreqCount, false, CBFM.SetTolACA, CBFM.SetMinACABlockDist, ...
                                                     Array.ScanAngle, true);
                    BuildSizeMatrixZBlockReduced(Const);
                    ZMoMReduced = AssembleReducedMatrix(Const, false, 1, blocks);
                    clear blocks
                else
                    [packed, blocks] = BuildMoMBlocksCBFM(Const, FreqCount, CBFM.UseSymmetryImpedanceMatrix, ...
                                                          CBFM.SetTolACA, CBFM.SetMinACABlockDist, Array.ScanAngle, true);
                    if isempty(packed)
                        BuildSizeMatrixZBlockReduced(Const);
                    end
                    if ~isempty(packed)
                        ZMoMReduced = packed;
                        clear packed;
                    elseif Array.MLCBFM
                        cd(Const.ProjectPath);
                        cd([Const.OutputDirName '/Temp']);
                        load BlockAndPolygonData ZMoMSymmetryMatrixSubarrays;
                        cd(Const.ProjectPath);
                        NMax = max(max(ZMoMSymmetryMatrixSubarrays));
                        clear ZMoMSymmetryMatrixSubarrays;
                        work = fullfile(Const.ProjectPath, Const.OutputDirName, 'Temp');
                        levelOne = {};
                        if matrixBufferFits(16 * double(NMax) * subarrayRank(work, FreqCount)^2)
                            levelOne = cell(NMax, 1);
                        end
                        for nSub = 1:NMax
                            ZMoMReduced = AssembleReducedMatrix(Const, CBFM.UseSymmetryImpedanceMatrix, ...
                                                                nSub, blocks);
                            if isempty(levelOne)
                                save(fullfile(work, sprintf('ZMoMReduced1_%d.mat', nSub)), 'ZMoMReduced');
                            else
                                levelOne{nSub} = ZMoMReduced;
                            end
                        end
                        cd(Const.ProjectPath);
                    else
                        % TO DO: reduced matrix for surface impedance
                        ZMoMReduced = AssembleReducedMatrix(Const, CBFM.UseSymmetryImpedanceMatrix, 1, blocks);
                    end
                    clear blocks
                end
                PW = CBFM.ExcitationField.PW;
                Vin = CBFM.ExcitationField.Vin;
                V = ComputeCBFExcitationVectors(Vin, PW, Const, Array, CBFM, FreqCount);
                if Array.MLCBFM
                    cd(Const.ProjectPath);
                    cd([Const.OutputDirName '/Temp']);
                    load BlockAndPolygonData ZMoMSymmetryMatrixSubarrays;
                    ZMoMReduced = levelOneBlock(levelOne, pwd, ZMoMSymmetryMatrixSubarrays(1, 1));
                    cd(Const.ProjectPath);
                    Display(Const, ['Solving the reduced matrix equation at level 1 (' num2str(size(ZMoMReduced, 1)) ' unknowns)...']);
                    YMoMReduced = MatrixInversion(ZMoMReduced);
                    if Const.DisplayConditionNumber
                        CondMat = norm(YMoMReduced, 2) * norm(ZMoMReduced, 2);
                        Display(Const, ['Matrix condition number: ' num2str(round(CondMat))]);
                    end
                    clear ZMoMReduced;
                    I = ComputeUnknownCurrentVectors(V, YMoMReduced);
                else
                    Display(Const, ['Solving the reduced matrix equation (' num2str(size(ZMoMReduced, ...
                                                                                         1)) ' unknowns)...']);
                    if Const.GaussianElimination
                        I = GaussianElimination(V, ZMoMReduced);
                        clear ZMoMReduced;
                    else
                        YMoMReduced = MatrixInversion(ZMoMReduced);
                        if Const.DisplayConditionNumber
                            CondMat = norm(YMoMReduced, 2) * norm(ZMoMReduced, 2);
                            Display(Const, ['Matrix condition number: ' num2str(round(CondMat))]);
                        end
                        clear ZMoMReduced;
                        I = ComputeUnknownCurrentVectors(V, YMoMReduced);
                    end
                end
                if Array.MLCBFM
                    if isfield(I, 'Transmit') && ~isfield(I, 'Receive')
                        J_CBFs = GenerateSubarrayCBFs(Const, CBFM, full(I.Transmit), FreqCount);
                    elseif ~isfield(I, 'Transmit') && isfield(I, 'Receive')
                        J_CBFs = GenerateSubarrayCBFs(Const, CBFM, full(I.Receive), FreqCount);
                    else
                        J_CBFs = GenerateSubarrayCBFs(Const, CBFM, full([I.Transmit I.Receive]), FreqCount);
                    end
                    if Array.RadiusGeneratingSecondaryCBFs
                        J_Sec = [];
                        Display(Const, ' ');
                        Display(Const, 'Generating secondary CBFs (level 2)...');
                        cd(Const.ProjectPath);
                        cd([Const.OutputDirName '/Temp']);
                        load BlockAndPolygonData rOffset;
                        cd(Const.ProjectPath);
                        Dist = sqrt(rOffset(:, 1).^2 + rOffset(:, 2).^2 + rOffset(:, 3).^2);
                        Index = find(Dist <= Array.RadiusGeneratingSecondaryCBFs & Dist > 0);
                        for nSub = 1:length(Index)
                            cd(Const.ProjectPath);
                            cd([Const.OutputDirName '/Temp']);
                            ZMoMReduced = levelOneBlock(levelOne, pwd, Index(nSub));
                            cd(Const.ProjectPath);
                            % Square matrix (always for identical subarrays), then also the reciprocal
                            % situation to improve symmetry
                            if size(ZMoMReduced, 1) == size(ZMoMReduced, 2)
                                J_Sec = [J_Sec YMoMReduced * ZMoMReduced * J_CBFs YMoMReduced * ...
                                         ZMoMReduced.' * J_CBFs];
                            else
                                J_Sec = [J_Sec YMoMReduced * ZMoMReduced * J_CBFs];
                            end
                        end
                        if CBFM.Threshold && size(J_Sec, 1) > 1
                            Display(Const, ['Reducing this number (a total of ' num2str(size(J_Sec, 2) + ...
                                                                                        size(J_CBFs, 2)) ') based on the user specified threshold...']);
                            J_CBFs = ReduceBasisFunctionSet([J_CBFs J_Sec], CBFM.Threshold, ...
                                                            CBFM.PlotSVSpectrum);
                            Display(Const, ['Number of retained orthonormal CBFs: ' num2str(size(J_CBFs, ...
                                                                                                 2))]);
                        else
                            Display(Const, ['SVD skipped. Number of retained CBFs: ' num2str(size(J_CBFs, 2))]);
                        end
                        clear J_Sec;
                    end
                    cd(Const.ProjectPath);
                    cd([Const.OutputDirName '/Temp']);
                    save('CBFsSubarray.mat', 'J_CBFs');
                    cd(Const.ProjectPath);
                    clear J_CBFs YMoMReduced;
                    ZMoMReduced = AssembleReducedMatrixLevel2(Const, CBFM.UseSymmetryImpedanceMatrix, levelOne);
                    clear levelOne
                    V = ComputeCBFExcitationVectorsLevel2(Vin, PW, Const, Array, CBFM, FreqCount);
                    Display(Const, ['Solving the reduced matrix equation at level 2 (' num2str(size(ZMoMReduced, 1)) ' unknowns)...']);
                    if Const.GaussianElimination
                        I = GaussianElimination(V, ZMoMReduced);
                        clear ZMoMReduced;
                    else
                        YMoMReduced = MatrixInversion(ZMoMReduced);
                        if Const.DisplayConditionNumber
                            CondMat = norm(YMoMReduced, 2) * norm(ZMoMReduced, 2);
                            Display(Const, ['Matrix condition number: ' num2str(round(CondMat))]);
                        end
                        clear ZMoMReduced;
                        I = ComputeUnknownCurrentVectors(V, YMoMReduced);
                    end
                end
                cd(Const.ProjectPath);
                cd(Const.OutputDirName);
                if ~isempty(Array.SubarrayOffsetPositions) && ~Array.MLCBFM
                    load('MeshOfUnitBlock.mat', 'Geom', 'Mesh');
                else
                    load('MeshOfEntireStructure.mat', 'Geom', 'Mesh');
                end
                cd(Const.ProjectPath);
            else
                cd(Const.ProjectPath);
                cd(Const.OutputDirName);
                load('MeshOfEntireStructure.mat', 'Geom', 'Mesh');
                cd(Const.ProjectPath);
                Mesh.Zs = ComputeSurfaceImpedance(Const, Mesh, FreqCount);
                if ~isempty(Array.SubarrayOffsetPositions)
                    NoOfImages = size(Array.SubarrayOffsetPositions, 1);
                    SourceRWGs = (1:size(Mesh.RWG, 1) / (NoOfImages + 1)).';
                    TolACA = CBFM.SetTolACA;
                else
                    SourceRWGs = (1:size(Mesh.RWG, 1)).';
                    TolACA = 0.0;
                end
                ObservationRWGs = SourceRWGs;
                Display(Const, ['Building MoM Matrix block for ' num2str(Const.Freq(FreqCount) / ...
                                                                         1e9) ' GHz...']);
                [ZBlock, ZIBC] = BuildImpedanceMatrixBlock(Const, Geom, Mesh, SourceRWGs, ...
                                                           ObservationRWGs, FreqCount, Array.ScanAngle, Array.SubarrayOffsetPositions, TolACA);
                if ~isempty(Array.SubarrayOffsetPositions)
                    cd(Const.ProjectPath);
                    cd(Const.OutputDirName);
                    load('MeshOfUnitBlock.mat', 'Geom', 'Mesh');
                    cd(Const.ProjectPath);
                end
                PW = ExcitationField.PW;
                Vin = ExcitationField.Vin;
                V = ComputeExcitationVectors(Geom, Mesh, Vin, PW, Const, FreqCount);
                Display(Const, 'Solving matrix equation...');
                if Const.GaussianElimination
                    I = GaussianElimination(V, ZBlock);
                    clear ZBlock;
                else
                    YMoM = MatrixInversion(ZBlock);
                    if Const.DisplayConditionNumber
                        CondMat = norm(YMoM, 2) * norm(ZBlock, 2);
                        Display(Const, ['Matrix condition number: ' num2str(round(CondMat))]);
                    end
                    clear ZBlock;
                    I = ComputeUnknownCurrentVectors(V, YMoM);
                end
            end

            NearField = [];
            if Const.NearField
                Display(Const, ['Computing near fields (both E and H) for all excitations...']);
                if isempty(Array.SubarrayOffsetPositions)
                    Index = find(Const.FreqNearField == Const.Freq(FreqCount));
                    if ~isempty(Index)
                        for Nexc = 1:size(I.Transmit, 2)
                            NearField.Transmit(:, :, Nexc) = ComputeNearField(Const, Geom, Mesh, ...
                                                                              I.Transmit(:, Nexc), FreqCount);
                        end
                        for Nexc = 1:size(I.Receive, 2)
                            NearField.Receive(:, :, Nexc) = ComputeNearField(Const, Geom, Mesh, ...
                                                                             I.Receive(:, Nexc), FreqCount);
                        end
                    end
                end
            end

            if ~isempty(Geom.Ports)
                Zant = AntennaImpedanceMatrix(V, I, Const, Mesh, Array, FreqCount);
                if Const.RadiationEfficiency
                    Pacc(FreqCount) = 0.5 * real((inv(Zant) * ExcitationField.Vin(:, 1))' * ...
                                                 ExcitationField.Vin(:, 1));
                    Pdiss(FreqCount) = 0.5 * real(I.Transmit(:, 1)' * ZIBC * I.Transmit(:, 1));
                    Prad(FreqCount) = Pacc(FreqCount) - Pdiss(FreqCount);
                    Display(Const, ['Radiation Efficiency (for 1st excitation only): ' num2str(Prad(FreqCount) / Pacc(FreqCount) * 100) '%']);

                end
                ElapsedTime = etime(clock, t);
                if Const.FarField && (isempty(Array.SubarrayOffsetPositions) || Array.MLCBFM)
                    if Const.CBFMethod
                        FieldV = SuperposOfCBFPatterns(Const, CBFM, I, Zant, FreqCount);
                    else
                        FieldV = FarField(Geom, Mesh, Const, I, ExcitationField, Zant, FreqCount);
                    end
                end
            else
                Const.PlotImpedances = false;
                Const.FarField = false;
                ElapsedTime = etime(clock, t);
            end
            Display(Const, ['Elapsed time for building and solving system at f='...
                            num2str(Const.Freq(FreqCount) / 1e9)...
                            ' GHz is ' num2str(floor(ElapsedTime / 60)) ' minutes and '...
                            num2str(round(ElapsedTime - floor(ElapsedTime / 60) * 60)) ' seconds']);
            FileName = ['EngineDataFreqNo' num2str(FreqCount) '.mat'];
            cd(Const.ProjectPath);
            cd(Const.OutputDirName);
            if Const.FarField
                save(FileName, 'Const', 'ExcitationField', 'Geom', 'Mesh', 'Array', 'I', 'FieldV', ...
                     'Zant', 'CBFM', 'NearField');
            elseif ~isempty(Geom.Ports)
                save(FileName, 'Const', 'ExcitationField', 'Geom', 'Mesh', 'Array', 'I', 'Zant', 'CBFM', ...
                     'NearField');
            else
                save(FileName, 'Const', 'ExcitationField', 'Geom', 'Mesh', 'Array', 'I', 'CBFM', ...
                     'NearField');
            end
            cd(Const.ProjectPath);
        end
        cd(Const.ProjectPath);
        cd(Const.OutputDirName);
        save('Pacc_Pdiss.mat', 'Pacc', 'Pdiss');
        cd(Const.ProjectPath);
    end

end

function rank = subarrayRank(work, freq)
    data = whos('-file', fullfile(work, sprintf('BlkDiagCBFsFreqNo%d.mat', freq)), 'BlkDiagCBFs');
    rank = data.size(2);
end
