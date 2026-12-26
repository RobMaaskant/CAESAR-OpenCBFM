function PhaseVector = CalculatePhaseSteeringVector(FreqArray, ElementPositions, ThetaScan, PhiScan)
    %
    % CalculatePhaseSteeringVector, computes the phase steering vector for phased arrays for a
    % particular scan angle.
    %
    %   USAGE:
    %   PhaseVector=CalculatePhaseSteeringVector(FreqArray,ElementPositions,ThetaScan,PhiScan)
    %
    %   INPUTS:
    %   FreqArray           = Array of frequencies for which the phase steering [Hz]
    %                         vector has to be computed
    %   ElementPositions    = Matrix [x1 y1 z1;
    %                                 x2 y2 z2;
    %                                       ...] with element positions [m]
    %   ThetaScan           = Theta scan angle [rad]
    %   PhiScan             = Phi scan angle [rad]
    %
    %   OUTPUTS:
    %   PhaseVector         = Resulting phase vector, number of rows are equal to the number
    %                         of elements and the number of columns to the number of frequencies

    k = 2 * pi * FreqArray / 3e8;
    PosX = ElementPositions(:, 1);
    PosY = ElementPositions(:, 2);
    PosZ = ElementPositions(:, 3);
    PhaseVector = exp(-j .* (PosX .* cos(PhiScan) .* sin(ThetaScan) + ...
                             PosY .* sin(PhiScan) .* sin(ThetaScan) + ...
                             PosZ .* cos(ThetaScan)) * k);

    return
