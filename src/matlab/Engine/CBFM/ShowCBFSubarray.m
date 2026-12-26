function [TxMax, TxMin, RxMax, RxMin] = ...
    ShowCBFSubarray(Const, Geom, Mesh, CBFM, J_CBFs, TxMax, TxMin, RxMax, RxMin, CBFNo, FreqCount)

    Freq = Const.FreqCurrentPlots;
    Const.FreqCurrentPlots = Const.Freq(FreqCount);
    I.Transmit = J_CBFs(:, CBFNo);
    I.Receive = [];
    Const.CBFMethod = true;
    Array.SubarrayOffsetPositions = [];
    Array.ScanAngle = [];
    Array.MLCBFM = false;

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load BlockAndPolygonData ZMoMSymmetryMatrixSubarrays;
    cd(Const.ProjectPath);

    J = GetCurCentroids(Geom, Mesh, Const, I, CBFM, Array.MLCBFM, FreqCount);
    [TxMax, TxMin, RxMax, RxMin] = PlotAverageSurfaceCurrent(J, Geom, Mesh, Const, Array, 1, TxMax, ...
                                                             TxMin, 1, RxMax, RxMin, FreqCount);

    return
