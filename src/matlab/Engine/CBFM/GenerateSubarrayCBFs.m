function J_CBFs = GenerateSubarrayCBFs(Const, CBFM, J_CBFs, FreqCount)

    Display(Const, ['Number of initially generated CBFs for a subarray: ' num2str(size(J_CBFs, 2))]);
    if CBFM.Threshold
        Display(Const, 'Reducing this number based on the user specified threshold...');
        if size(J_CBFs, 2) > 1
            J_CBFs = ReduceBasisFunctionSet(J_CBFs, CBFM.Threshold, CBFM.PlotSVSpectrum);
        end
        Display(Const, ['Number of retained orthonormal CBFs: ' num2str(size(J_CBFs, 2))]);
    else
        Display(Const, ['SVD skipped. Number of retained CBFs: ' num2str(size(J_CBFs, 2))]);
    end
    if CBFM.ShowCBFCurrent
        cd(Const.ProjectPath);
        cd(Const.OutputDirName);
        load('MeshOfUnitBlock.mat', 'Geom', 'Mesh');
        cd(Const.ProjectPath);
        [TxMax, TxMin, RxMax, RxMin] = ShowCBFSubarray(Const, Geom, Mesh, CBFM, J_CBFs, [], [], [], [], ...
                                                       1, FreqCount);
    end
    cd(Const.ProjectPath);
    cd(Const.OutputDirName);
    save('CBFsSubarray.mat', 'J_CBFs');
    cd(Const.ProjectPath);

    return
