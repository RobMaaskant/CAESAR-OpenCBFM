function V = ComputeExcitationVectors(Geom, Mesh, Vin, PW, Const, FreqCount)

    rCommonEdge = Mesh.rCommonEdge;
    x = Geom.x;
    y = Geom.y;
    z = Geom.z;
    RWG = Mesh.RWG;
    NumberOfRWG = size(Mesh.RWG, 1);
    Ports = Geom.Ports;
    RWGPortIndex = Geom.RWGPortIndex;
    k = Const.k(FreqCount);
    rc = Mesh.rc;
    NumberOfTriangles = size(rc, 1);
    l = Mesh.l;
    GNDtriIndex = Mesh.GNDtriIndex;

    clear Geom Mesh ExcitationField Const;

    % Antenna ports (Source RWGs)
    % NumberOfPorts=size(Ports,1);
    NumberOfPorts = length(RWGPortIndex);
    V.RWGPortIndex = RWGPortIndex;

    % Compute MoM voltage excitation vectors for the transmit cases defined by
    % the user
    NumberOfTransmitCases = size(Vin, 1);
    if NumberOfTransmitCases
        V.Transmit = sparse(NumberOfRWG, NumberOfTransmitCases);
        V.Transmit(RWGPortIndex, :) = -Vin.' .* repmat(l(RWGPortIndex), 1, NumberOfTransmitCases);
    else
        V.Transmit = [];
    end

    % Generating MoM voltage excitation vectors for computing the antenna port
    % input admittance matrix (later transformed to impedance matrix)
    if NumberOfPorts
        Vi = eye(NumberOfPorts); % Generate antenna excitation vector
        V.Yant = sparse(NumberOfRWG, NumberOfPorts); % MoM excitation vector
        V.Yant(RWGPortIndex, :) = -Vi .* repmat(l(RWGPortIndex), 1, NumberOfPorts);
    end

    % Compute MoM voltage excitation vectors for Plane Wave incidence
    NoOfIncidentPW = size(PW, 1);
    V.Receive = zeros(NumberOfRWG, NoOfIncidentPW);
    RhoPlusObservation = rc(RWG(:, 5), :) - [x(RWG(:, 1)) y(RWG(:, 1)) z(RWG(:, 1))];
    RhoMinusObservation = -(rc(RWG(:, 6), :) - [x(RWG(:, 3)) y(RWG(:, 3)) z(RWG(:, 3))]);
    for n = 1:NoOfIncidentPW
        ETheta = PW(n, 1);
        EPhi = PW(n, 2);
        Theta0 = PW(n, 3);
        Phi0 = PW(n, 4);
        Theta0UnitVec = [cos(Theta0) * cos(Phi0) cos(Theta0) * sin(Phi0) -sin(Theta0)];
        Theta0UnitVec = repmat(Theta0UnitVec, NumberOfTriangles, 1);
        Phi0UnitVec = [-sin(Phi0) cos(Phi0) 0];
        Phi0UnitVec = repmat(Phi0UnitVec, NumberOfTriangles, 1);
        kVector = k * ([sin(Theta0) * cos(Phi0) sin(Theta0) * sin(Phi0) cos(Theta0)]);
        kVector = repmat(kVector, NumberOfTriangles, 1);
        InnerProduct = sum(rc .* kVector, 2);
        PhaseGradientVector = exp(j .* InnerProduct);
        Temp = (ETheta .* Theta0UnitVec + EPhi .* Phi0UnitVec);
        Ei_rc = [Temp(:, 1) .* PhaseGradientVector ...
                 Temp(:, 2) .* PhaseGradientVector ...
                 Temp(:, 3) .* PhaseGradientVector];
        Ei_rc(GNDtriIndex, :) = 0;
        V.Receive(:, n) = -l .* (sum(Ei_rc(RWG(:, 5), :) .* RhoPlusObservation, 2) + sum(Ei_rc(RWG(:, ...
                                                                                                   6), :) .* RhoMinusObservation, 2)) ./ 2;
    end

    return
