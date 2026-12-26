function Test = TestIfPointsOnLine(r1, r2, r3)
    %
    % TestIfPointsOnLine, tests whether 3 points r1, r2 and r3 are on a line.
    %
    %   USAGE:
    %   Test=TestIfPointsOnLine(r1,r2,r3)
    %
    %   INPUTS:
    %   r1              = First point, format: [x1,y1,z1]
    %   r2              = Second point, format: [x2,y2,z2]
    %   r3              = Third point, format: [x3,y3,z3]
    %
    %   OUTPUTS:
    %   Test            = Flag indicating whether points are on a line, format: true|false

    Tol = 1e-10;
    Normal = cross(r2 - r1, r3 - r2);
    if sum(abs(Normal), 2) < Tol
        Test = true;
    else
        Test = false;
    end

    return
