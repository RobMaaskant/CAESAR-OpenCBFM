function J11 = GenerateSecondaryCBFs(FreqCount, BlockNo, CBFM, Const)

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load(['BlockforGeneratingCBFs' num2str(BlockNo) '.mat'], 'Geom', 'Mesh', 'RWGTaper');
    load('BlockAndPolygonData.mat', 'SecondaryBlocks', 'TrianglesPerBlock', 'BlockArrayPositions', ...
         'CBFBlocks');
    SecondaryBlock = SecondaryBlocks(BlockNo).BlockPosAndCBFBlockIndex;
    cd(Const.ProjectPath);

    % Compute secondary CBFs due to primary CBFs
    Tol = 1e10;
    V.Receive = [];
    % Vector indicating the block position for generating the secondary CBFs
    SecondaryBlockPos = BlockArrayPositions(CBFBlocks(BlockNo), :);
    for n = 1:size(SecondaryBlock, 1)
        cd(Const.ProjectPath);
        cd([Const.OutputDirName '/Temp']);
        load(['CBFsBlock' num2str(SecondaryBlock(n, 4)) '.mat'], 'J_CBFs', 'GeomBlock', 'MeshBlock');
        cd(Const.ProjectPath);
        % Vector indicating the block position with primary CBFs
        PrimaryBlockPos = BlockArrayPositions(CBFBlocks(SecondaryBlock(n, 4)), :);
        % First triangles assumed to be always in main block
        TrianglesInMainBlock = 1:length(find(TrianglesPerBlock == SecondaryBlock(n, 4)));
        % Actual vector to be added to primary block position to proper offset to secondary block
        % position
        OffsetVector = SecondaryBlockPos + SecondaryBlock(n, 1:3) - PrimaryBlockPos;
        GeomBlock.x = GeomBlock.x + OffsetVector(1); % Give proper offset between blocks
        GeomBlock.y = GeomBlock.y + OffsetVector(2);
        GeomBlock.z = GeomBlock.z + OffsetVector(3);
        MeshBlock.rc = [MeshBlock.rc(:, 1) + OffsetVector(1) MeshBlock.rc(:, 2) + ...
                        OffsetVector(2) MeshBlock.rc(:, 3) + OffsetVector(3)];
        % MIGHT GO WRONG IN SOME CASES!!
        CommonTriangles = find(ismember(round(MeshBlock.rc(TrianglesInMainBlock, :) * Tol) / Tol, ...
                                        round(Mesh.rc * Tol) / Tol, 'rows'));
        if isempty(CommonTriangles)
            GeomSecondary.x = [Geom.x; GeomBlock.x];
            GeomSecondary.y = [Geom.y; GeomBlock.y];
            GeomSecondary.z = [Geom.z; GeomBlock.z];
            MeshSecondary.tri = [Mesh.tri; MeshBlock.tri + size(Geom.x, 1)];
            MeshSecondary.RWG = [Mesh.RWG; [MeshBlock.RWG(:, [1 2 3 4]) + size(Geom.x, ...
                                                                               1) MeshBlock.RWG(:, [5 6]) + size(Mesh.tri, 1)]];
            % Surface impedance of source block not relevant
            MeshSecondary.Zs = [Mesh.Zs; zeros(size(MeshBlock.tri, 1), 1)];
            ObservationRWGs = [1:size(Mesh.RWG, 1)];
            SourceRWGs = find(ismember(MeshBlock.RWG(:, 5), TrianglesInMainBlock) & ...
                              ismember(MeshBlock.RWG(:, 6), TrianglesInMainBlock));
            Jn = J_CBFs(SourceRWGs, :);
            SourceRWGs = SourceRWGs + size(Mesh.RWG, 1);

            %         MeshSecondary.GNDtriIndex=[];
            %         GeomSecondary.Ports=[];
            %         GeomSecondary.RWGPortIndex=[];
            %         figure; ShowMeshedGeometry(GeomSecondary,MeshSecondary);

            Zmn = BuildImpedanceMatrixBlock(Const, GeomSecondary, MeshSecondary, SourceRWGs, ...
                                            ObservationRWGs, FreqCount, [0 0], [], 0.0);
            V.Receive = [V.Receive Zmn * Jn];
        end
    end

    if isempty(V.Receive)
        cd(Const.ProjectPath);
        cd([Const.OutputDirName '/Temp']);
        load(['CBFsBlock' num2str(BlockNo) '.mat'], 'J_CBFs');
        cd(Const.ProjectPath);
        J11 = J_CBFs; % Primaries only
    else
        cd(Const.ProjectPath);
        cd([Const.OutputDirName '/Temp']);
        load(['YMoM_Block' num2str(BlockNo) '.mat'], 'YMoM');
        cd(Const.ProjectPath);
        I = ComputeUnknownCurrentVectors(V, YMoM);
        J11 = I.Receive;
        clear I;

        % Taper CBFs if requested and plot first CBF if requested
        if CBFM.PostTaperFunctionType
            RedundantRWGs = find(RWGTaper == 0);
            J11 = J11 .* repmat(RWGTaper, 1, size(J11, 2));
            J11(RedundantRWGs, :) = [];
            %    if CBFM.ShowCBFCurrent
            %        [TxMax,TxMin,RxMax,RxMin]=ShowCBF(Const,Geom,Mesh,CBFM,ExcitationField,J11,TxMax,TxMin,RxMax,RxMin,1,FreqCount);

            %        for n=1:size(J11,2)
            %            figure; stem3(Mesh.rCommonEdge(:,1),Mesh.rCommonEdge(:,2),abs(J11(:,n)))
            %            title(['BlockNo ' num2str(BlockNo) ', CBFNo ' num2str(n)])
            %        end
            %    end
        end

        cd(Const.ProjectPath);
        cd([Const.OutputDirName '/Temp']);
        load(['CBFsBlock' num2str(BlockNo) '.mat'], 'J_CBFs');
        cd(Const.ProjectPath);

        J11 = [J_CBFs J11]; % Primaries + Secondaries

        % Reduce and orthonormalize CBFs
        Threshold = CBFM.Threshold;
        PlotSVSpectrum = CBFM.PlotSVSpectrum;

        Display(Const, ['Total number of primary and secondary CBFs: ' num2str(size(J11, 2))]);
        if Threshold
            Display(Const, 'Reducing this number based on the user specified threshold...');
            J11 = ReduceBasisFunctionSet(J11, Threshold, PlotSVSpectrum);
            Display(Const, ['Number of retained orthonormal CBFs: ' num2str(size(J11, 2))]);
        else
            Display(Const, ['SVD skipped. Number of retained CBFs: ' num2str(size(J11, 2))]);
        end

    end

    return
