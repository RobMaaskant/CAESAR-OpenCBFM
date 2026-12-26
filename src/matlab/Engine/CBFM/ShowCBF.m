function [TxMax, TxMin, RxMax, RxMin] = ...
    ShowCBF(Const, Geom, Mesh, CBFM, J_CBFs, TxMax, TxMin, RxMax, RxMin, CBFNo, FreqCount)

    Const.FreqCurrentPlots = Const.Freq(FreqCount);
    I.Transmit = J_CBFs(:, CBFNo);
    I.Receive = [];
    Const.CBFMethod = 0;
    Array.SubarrayOffsetPositions = [];
    Array.ScanAngle = [];
    Array.MLCBFM = false;
    J = GetCurCentroids(Geom, Mesh, Const, I, CBFM, Array.MLCBFM, FreqCount);
    [TxMax, TxMin, RxMax, RxMin] = PlotAverageSurfaceCurrent(J, Geom, Mesh, Const, Array, 1, TxMax, ...
                                                             TxMin, 1, RxMax, RxMin, FreqCount);

    return
