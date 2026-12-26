function [Area, UnitNormal] = AreaNormalTriangle(r1, r2, r3)
    %
    % AreaNormalTriangle, determines the area of triangles as well as the unit normal vectors.
    %
    %   USAGE:
    %   [Area,UnitNormal]=AreaNormalTriangle(r1,r2,r3)
    %
    %   INPUTS:
    % r1              = First vertex (x1,y1,z1) of triangles T1, T2, T3,... , format:
    % [x1_T1,y1_T1,z1_T1; x1_T2,y1_T2,z1_T2; ...]
    %   r2              = Second vertex (x2,y2,z2) of triangles T1, T2, T3,... , format: [x2_T1,y2_T1,z2_T1; x2_T2,y2_T2,z2_T2; ...]
    %   r3              = Third vertex (x3,y3,z3) of triangles T1, T2, T3,... , format: [x3_T1,y3_T1,z3_T1; x3_T2,y3_T2,z3_T2; ...]
    %
    %   OUTPUTS:
    %   Area            = Area of all triangles, format: [A1;A2;A3;...]
    %   UnitNormal      = Unit normals of all triangles, format: [x_T1,y_T1,z_T1; x_T2,y_T2,z_T2; ...]

    Normal = VectorProduct(r2 - r1, r3 - r1);
    LengthNormal = sqrt(Normal(:, 1).^2 + Normal(:, 2).^2 + Normal(:, 3).^2);
    Area = 0.5 * LengthNormal;
    Index = find(LengthNormal == 0);
    LengthNormal(Index) = 1;
    UnitNormal = [Normal(:, 1) ./ LengthNormal Normal(:, 2) ./ LengthNormal Normal(:, 3) ./ LengthNormal];

    return
