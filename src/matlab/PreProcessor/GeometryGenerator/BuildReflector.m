function Polygons = ...
    BuildReflector(F, D, N_SegPerPanel, N_Panels, PhiInterval, HoleDiameter, FillHole)
    %
    % BuildReflector, constructs a parabolic reflector or sector of the reflector.
    %
    %   USAGE:
    %   Polygons=BuildReflector(F,D,N_SegPerPanel,N_Panels,PhiInterval,HoleDiameter,FillHole)
    %
    %   INPUTS:
    %   F               = Focal Length in [m]
    %   D               = Diameter of the reflector in [m]
    %   N_SegPerPanel   = Number of segments per panel [-]
    %   N_Panels        = Number of panels [-]
    %   PhiInterval     = Angular interval for the sector of the reflector [-], format: [Phistart Phistop]
    %   HoleDiameter    = Diameter of hole in the center of reflector, which has to be larger than 0 [m]
    %   FillHole        = Fills the hole in the center of reflector, format: true|false
    %
    %   OUTPUTS:
    % Polygons        = Coordinates of polygons for all segments of the reflector, format: [x y z
    % PolygonNumber]

    SegmentSize = 0.5 * (D - HoleDiameter) / N_SegPerPanel;
    EdgeSegmentSize = SegmentSize / 10;
    Rho = [0.5 * HoleDiameter 0.5 * HoleDiameter + 2 * EdgeSegmentSize 0.5 * HoleDiameter + ...
           SegmentSize:SegmentSize:0.5 * D - EdgeSegmentSize 0.5 * D - EdgeSegmentSize 0.5 * D];
    SectorSize = (PhiInterval(2) - PhiInterval(1)) / N_Panels;
    Phi = [PhiInterval(1):SectorSize:PhiInterval(2)];
    Z = Rho.^2 / (4 * F);

    Polygons = [];
    for n = 1:(length(Rho) - 1)
        for m = 1:(length(Phi) - 1)
            PolygonNo = (n - 1) * (length(Phi) - 1) + m;
            x = Rho(n) * cos(Phi(m));
            y = Rho(n) * sin(Phi(m));
            z = Z(n);
            Polygons = [Polygons; x y z PolygonNo];
            x = Rho(n + 1) * cos(Phi(m));
            y = Rho(n + 1) * sin(Phi(m));
            z = Z(n + 1);
            Polygons = [Polygons; x y z PolygonNo];
            x = Rho(n + 1) * cos(Phi(m + 1));
            y = Rho(n + 1) * sin(Phi(m + 1));
            z = Z(n + 1);
            Polygons = [Polygons; x y z PolygonNo];
            x = Rho(n) * cos(Phi(m + 1));
            y = Rho(n) * sin(Phi(m + 1));
            z = Z(n);
            Polygons = [Polygons; x y z PolygonNo];
        end
    end

    if FillHole
        z = Z(1);
        PolygonNo = PolygonNo + 1;
        for m = 1:length(Phi)
            x = Rho(1) * cos(Phi(m));
            y = Rho(1) * sin(Phi(m));
            Polygons = [Polygons; x y z PolygonNo];
        end
    end

    return
