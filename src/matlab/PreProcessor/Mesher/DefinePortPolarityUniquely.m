function [Mesh, Geom] = DefinePortPolarityUniquely(Mesh, Geom)

    x = Geom.x;
    y = Geom.y;
    z = Geom.z;
    RWG = Mesh.RWG;
    Ports = Geom.Ports;
    rCommonEdge = Mesh.rCommonEdge;

    RWGPortIndex = [];
    NumberOfPorts = size(Ports, 1);
    for n = 1:NumberOfPorts
        rDiff = rCommonEdge - repmat(Ports(n, 1:3), size(rCommonEdge, 1), 1);
        [MinValue, Index] = min(sqrt(rDiff(:, 1).^2 + rDiff(:, 2).^2 + rDiff(:, 3).^2));
        RWGPortIndex(n) = Index;
        PolarityVector = [x(RWG(RWGPortIndex(n), 3)) - x(RWG(RWGPortIndex(n), 1))
                          y(RWG(RWGPortIndex(n), 3)) - y(RWG(RWGPortIndex(n), 1))
                          z(RWG(RWGPortIndex(n), 3)) - z(RWG(RWGPortIndex(n), 1))];
        if sum(PolarityVector == 0, 1) == 2
            if sum(PolarityVector, 1) < 0
                Temp = RWG(RWGPortIndex(n), 3);
                RWG(RWGPortIndex(n), 3) = RWG(RWGPortIndex(n), 1);
                RWG(RWGPortIndex(n), 1) = Temp;
                Temp = RWG(RWGPortIndex(n), 5);
                RWG(RWGPortIndex(n), 5) = RWG(RWGPortIndex(n), 6);
                RWG(RWGPortIndex(n), 6) = Temp;
            end
        elseif (sum(PolarityVector < 0, 1) >= 2) | ... % If polarity vector does not point into positive x, y and z-direction, then flip T+ and T- of RWG
                ((sum(PolarityVector < 0, 1) == 1) & (find(PolarityVector < 0) ~= 3))
            Temp = RWG(RWGPortIndex(n), 3);
            RWG(RWGPortIndex(n), 3) = RWG(RWGPortIndex(n), 1);
            RWG(RWGPortIndex(n), 1) = Temp;
            Temp = RWG(RWGPortIndex(n), 5);
            RWG(RWGPortIndex(n), 5) = RWG(RWGPortIndex(n), 6);
            RWG(RWGPortIndex(n), 6) = Temp;
        end
    end

    Mesh.RWG = RWG;
    Geom.RWGPortIndex = RWGPortIndex;

    return
