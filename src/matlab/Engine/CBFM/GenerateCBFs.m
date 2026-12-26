function [J11, Geom, Mesh, GlobalRWGIndex] = ...
    GenerateCBFs(FreqCount, BlockNo, CBFM, Const, CBFBlocks, ExcitationField)

    % Extract primary block and direct interconnected blocks
    [Mesh, Geom, GlobalRWGIndex, RWGPortIndicesInMainBlock] = ExtractBlockForGeneratingCBFs(Const, ...
                                                                                            CBFBlocks(BlockNo));
    Mesh.Zs = zeros(size(Mesh.tri, 1), 1); % PEC material

    % Display block for generating CBFs
    RWGTest = 0;
    if CBFM.ShowCBFBlocks
        figure;
        hold on;
        ShowMeshedGeometry(Geom, Mesh);
        if RWGTest
            MeshDiagnosis(Geom, Mesh);
        end
        title(['Geometry of block ' num2str(BlockNo) ' for generating CBFs, this block has ' num2str(size(Mesh.RWG, 1)) ' RWGs'], 'FontSize', 12, 'FontWeight', 'bold');
    end
    Display(Const, ' ');
    Display(Const, ['Block No ' num2str(BlockNo) ':']);

    % Build admittance matrix for this block
    SourceRWGs = (1:size(Mesh.RWG, 1)).';
    ObservationRWGs = SourceRWGs;
    Display(Const, ['Building matrix equation for this block (' num2str(length(SourceRWGs)) ' unknowns)...']);
    if isfield(Const, 'RamAssembly') && Const.RamAssembly
        ZBlock = tsa112Matrix(Const, GlobalRWGIndex, GlobalRWGIndex);
    else
        ZBlock = BuildImpedanceMatrixBlock(Const, Geom, Mesh, SourceRWGs, ObservationRWGs, ...
                                           FreqCount, [0 0], [], 0.0);
    end
    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    save(['BlockforGeneratingCBFs' num2str(BlockNo) '.mat'], 'Geom', 'Mesh');
    cd(Const.ProjectPath);
    if Const.GaussianElimination && ~CBFM.RadiusGeneratingSecondaryCBFs
        VTemp.Receive = [];
        VTemp.Transmit = [];
    else
        Display(Const, 'Solving matrix equation for this block...');
        YMoM = MatrixInversion(ZBlock);
        clear ZBlock;
        cd(Const.ProjectPath);
        cd([Const.OutputDirName '/Temp']);
        save(['YMoM_Block' num2str(BlockNo) '.mat'], 'YMoM');
        cd(Const.ProjectPath);
    end

    % Compute CBFs due to several excitation sources
    Display(Const, 'Generating CBFs...');
    J11 = [];

    NoOfPorts = length(Geom.RWGPortIndex); % Generate CBFs by exciting ports and original incident PW field
    Vin = eye(NoOfPorts);
    PW = CBFM.ExcitationField.PW;
    if ~isempty(Vin) | ~isempty(PW)
        V = ComputeExcitationVectors(Geom, Mesh, Vin, PW, Const, FreqCount);
        if Const.GaussianElimination && ~CBFM.RadiusGeneratingSecondaryCBFs
            VTemp.Receive = [VTemp.Receive V.Receive];
            VTemp.Transmit = [VTemp.Transmit V.Transmit];
        else
            I = ComputeUnknownCurrentVectors(V, YMoM);
            J11 = [J11 I.Receive I.Transmit];
        end
    end

    PW = [];
    Vin = []; % Generate CBFs by PWS if requested
    if CBFM.PWSDeltaTheta && CBFM.PWSDeltaPhi
        Theta = [-pi:CBFM.PWSDeltaTheta:pi - 1e-10];
        if ~mod(CBFM.PWSDeltaPhi, 2 * pi)
            Phi = 0;
        else
            Phi = [0:CBFM.PWSDeltaPhi:pi - 1e-10];
        end
        [Theta, Phi] = ndgrid(Theta, Phi);
        Theta = reshape(Theta, [size(Theta, 1) * size(Theta, 2) 1]);
        Phi = reshape(Phi, [size(Phi, 1) * size(Phi, 2) 1]);
        switch num2str(CBFM.Polarizations)
            case num2str([1 0])
                PW = [repmat([1 0], size(Theta, 1), 1) Theta Phi];
            case num2str([0 1])
                PW = [repmat([0 1], size(Theta, 1), 1) Theta Phi];
            otherwise
                PW = [repmat([1 0], size(Theta, 1), 1) Theta Phi; ...
                      repmat([0 1], size(Theta, 1), 1) Theta Phi];
        end
    end
    if ~isempty(CBFM.UserDefinedPWS)
        PW = [PW; CBFM.UserDefinedPWS];
    end
    if ~isempty(PW)
        V = ComputeExcitationVectors(Geom, Mesh, Vin, PW, Const, FreqCount);
        if Const.GaussianElimination && ~CBFM.RadiusGeneratingSecondaryCBFs
            VTemp.Receive = [VTemp.Receive V.Receive];
        else
            I = ComputeUnknownCurrentVectors(V, YMoM);
            J11 = [J11 I.Receive];
        end
    end

    if Const.GaussianElimination && ~CBFM.RadiusGeneratingSecondaryCBFs
        Display(Const, 'Solving matrix equation for this block through Gaussian elimination...');
        I = GaussianElimination(VTemp, ZBlock);
        clear ZBlock;
        J11 = [J11 I.Transmit I.Receive];
    else
        clear YMoM;
    end

    % Plot first CBF
    if CBFM.ShowCBFCurrent
        [TxMax, TxMin, RxMax, RxMin] = ShowCBF(Const, Geom, Mesh, CBFM, J11, [], [], [], [], 1, FreqCount);
    end

    RWGTaper = [];
    % Taper CBFs if requested and plot first CBF if requested
    if CBFM.PostTaperFunctionType
        RWGTaper = ComputeTaperProfileRWGs(BlockNo, Mesh, Geom, CBFM.RadiusPostTaperFunction, ...
                                           CBFM.PostTaperFunctionType, CBFM.PostTaperOffset, ...
                                           CBFM.PlotTaper, Const.ProjectPath, Const.OutputDirName);
        [Mesh, Geom, RWGTaper, GlobalRWGIndex] = RemoveRWGsWithZeroTaper(RWGTaper, Mesh, Geom, ...
                                                                         GlobalRWGIndex);
        RedundantRWGs = find(RWGTaper == 0);
        J11 = J11 .* repmat(RWGTaper, 1, size(J11, 2));
        J11(RedundantRWGs, :) = [];
        if CBFM.ShowCBFCurrent
            [TxMax, TxMin, RxMax, RxMin] = ShowCBF(Const, Geom, Mesh, CBFM, J11, TxMax, TxMin, RxMax, ...
                                                   RxMin, 1, FreqCount);
        end
    end
    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    save(['BlockforGeneratingCBFs' num2str(BlockNo) '.mat'], 'RWGTaper', '-append');
    cd(Const.ProjectPath);

    % Reduce and orthonormalize CBFs
    Threshold = CBFM.Threshold;
    PlotSVSpectrum = CBFM.PlotSVSpectrum;

    Display(Const, ['Number of initially generated CBFs: ' num2str(size(J11, 2))]);
    if Threshold
        Display(Const, 'Reducing this number based on the user specified threshold...');
        J11 = ReduceBasisFunctionSet(J11, Threshold, PlotSVSpectrum);
        Display(Const, ['Number of retained orthonormal CBFs: ' num2str(size(J11, 2))]);
    else
        Display(Const, ['SVD skipped. Number of retained CBFs: ' num2str(size(J11, 2))]);
    end
    if isfield(CBFM, 'RealBasis') && CBFM.RealBasis
        J11 = realCurrentBasis(J11);
        Display(Const, sprintf('Independent real current modes: %d', size(J11, 2)));
    end

    return
