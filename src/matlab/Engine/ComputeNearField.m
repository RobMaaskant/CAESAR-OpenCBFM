function NearField = ComputeNearField(Const, Geom, Mesh, In, FreqIndex)

    % See Balanis, Advanced Electromagnetics, pp. 282-284.

    NoOfPoints = size(Const.NearFieldPoints, 1);
    NoOfSources = size(Mesh.RWG, 1);
    NearField.E = zeros(NoOfPoints, 3);
    NearField.H = zeros(NoOfPoints, 3);

    W = [0.3333333333 0.3333333333 0.3333333333 0.2250000000
         0.0597158718 0.4701420641 0.4701420641 0.1323941528
         0.4701420641 0.0597158718 0.4701420641 0.1323941528
         0.4701420641 0.4701420641 0.0597158718 0.1323941528
         0.7974269854 0.1012865073 0.1012865073 0.1259391805
         0.1012865073 0.7974269854 0.1012865073 0.1259391805
         0.1012865073 0.1012865073 0.7974269854 0.1259391805];

    if NoOfPoints <= NoOfSources
        r1 = [[Geom.x(Mesh.RWG(:, 1)) Geom.y(Mesh.RWG(:, 1)) Geom.z(Mesh.RWG(:, 1))]
              % [r1TPlus; r1TMinus]; T+ and T- Triangles in one turn
              [Geom.x(Mesh.RWG(:, 3)) Geom.y(Mesh.RWG(:, 3)) Geom.z(Mesh.RWG(:, 3))]];
        r2 = [Geom.x(Mesh.RWG(:, 2)) Geom.y(Mesh.RWG(:, 2)) Geom.z(Mesh.RWG(:, 2))];
        r2 = [r2; r2];
        r3 = [Geom.x(Mesh.RWG(:, 4)) Geom.y(Mesh.RWG(:, 4)) Geom.z(Mesh.RWG(:, 4))];
        r3 = [r3; r3];
        T = [Mesh.RWG(:, 5); Mesh.RWG(:, 6)];
        l = [Mesh.l; Mesh.l];
        I = [In; -In]; % Flip to let Rho point correctly in T-

        for m = 1:NoOfPoints
            Ex = 0;
            Ey = 0;
            Ez = 0;
            Hx = 0;
            Hy = 0;
            Hz = 0;
            for n = 1:7
                ra = W(n, 1) * r1 + W(n, 2) * r2 + W(n, 3) * r3;
                r = [Const.NearFieldPoints(m, 1) - ra(:, 1) Const.NearFieldPoints(m, 2) - ra(:, ...
                                                                                             2) Const.NearFieldPoints(m, 3) - ra(:, 3)];
                R = sqrt(r(:, 1).^2 + r(:, 2).^2 + r(:, 3).^2);
                Rho = ra - r1; % Rho vector pointing from corner vertex into triangle
                % Constant 2A divided out, current is pointing correctly because of polarity in In
                J = [l .* Rho(:, 1) .* I l .* Rho(:, 2) .* I l .* Rho(:, 3) .* I];

                R3 = R.^3;
                jkR = j * Const.k(FreqIndex) * R;
                e_jkR = exp(-jkR);
                G0 = (1 + jkR) ./ R3 .* e_jkR;
                G1 = (-1 - jkR - jkR.^2) ./ R3 .* e_jkR;
                G2 = (3 + 3 * jkR + jkR.^2) ./ R.^5 .* e_jkR;
                C = G2 .* (r(:, 1) .* J(:, 1) + r(:, 2) .* J(:, 2) + r(:, 3) .* J(:, 3));

                Hx = Hx + W(n, 4) * (r(:, 3) .* J(:, 2) - r(:, 2) .* J(:, 3)) .* G0;
                Hy = Hy + W(n, 4) * (r(:, 1) .* J(:, 3) - r(:, 3) .* J(:, 1)) .* G0;
                Hz = Hz + W(n, 4) * (r(:, 2) .* J(:, 1) - r(:, 1) .* J(:, 2)) .* G0;
                Ex = Ex + W(n, 4) * (G1 .* J(:, 1) + r(:, 1) .* C);
                Ey = Ey + W(n, 4) * (G1 .* J(:, 2) + r(:, 2) .* C);
                Ez = Ez + W(n, 4) * (G1 .* J(:, 3) + r(:, 3) .* C);
            end
            NearField.H(m, 1) = 0.5 * sum(Hx, 1); % 0.5 is because of quadrature rule
            NearField.H(m, 2) = 0.5 * sum(Hy, 1);
            NearField.H(m, 3) = 0.5 * sum(Hz, 1);
            NearField.E(m, 1) = 0.5 * sum(Ex, 1);
            NearField.E(m, 2) = 0.5 * sum(Ey, 1);
            NearField.E(m, 3) = 0.5 * sum(Ez, 1);
        end

        NearField.H = NearField.H / (4 * pi);
        NearField.E = -j * NearField.E / (4 * pi * Const.Omega(FreqIndex) * Const.Epsilon * Const.Epsilonr);

    else
        Ex = zeros(NoOfPoints, 1);
        Ey = zeros(NoOfPoints, 1);
        Ez = zeros(NoOfPoints, 1);
        Hx = zeros(NoOfPoints, 1);
        Hy = zeros(NoOfPoints, 1);
        Hz = zeros(NoOfPoints, 1);
        for m = 1:NoOfSources
            r1 = [[Geom.x(Mesh.RWG(m, 1)) Geom.y(Mesh.RWG(m, 1)) Geom.z(Mesh.RWG(m, 1))]
                  % [r1TPlus; r1TMinus]; T+ and T- Triangles in one turn
                  [Geom.x(Mesh.RWG(m, 3)) Geom.y(Mesh.RWG(m, 3)) Geom.z(Mesh.RWG(m, 3))]];
            r2 = [Geom.x(Mesh.RWG(m, 2)) Geom.y(Mesh.RWG(m, 2)) Geom.z(Mesh.RWG(m, 2))];
            r2 = [r2; r2];
            r3 = [Geom.x(Mesh.RWG(m, 4)) Geom.y(Mesh.RWG(m, 4)) Geom.z(Mesh.RWG(m, 4))];
            r3 = [r3; r3];
            T = [Mesh.RWG(m, 5); Mesh.RWG(m, 6)];
            l = [Mesh.l(m); Mesh.l(m)];
            I = [In(m); -In(m)]; % Flip to let Rho point correctly in T-

            for n = 1:7
                ra = W(n, 1) * r1 + W(n, 2) * r2 + W(n, 3) * r3;
                rPlus = [Const.NearFieldPoints(:, 1) - ra(1, 1) Const.NearFieldPoints(:, 2) - ra(1, ...
                                                                                                 2) Const.NearFieldPoints(:, 3) - ra(1, 3)];
                rMinus = [Const.NearFieldPoints(:, 1) - ra(2, 1) Const.NearFieldPoints(:, 2) - ra(2, ...
                                                                                                  2) Const.NearFieldPoints(:, 3) - ra(2, 3)];
                RPlus = sqrt(rPlus(:, 1).^2 + rPlus(:, 2).^2 + rPlus(:, 3).^2);
                RMinus = sqrt(rMinus(:, 1).^2 + rMinus(:, 2).^2 + rMinus(:, 3).^2);
                Rho = ra - r1; % Rho vector pointing from corner vertex into triangle
                % Constant 2A divided out, current is pointing correctly because of polarity in In
                J = [l .* Rho(:, 1) .* I l .* Rho(:, 2) .* I l .* Rho(:, 3) .* I];

                R3Plus = RPlus.^3;
                R3Minus = RMinus.^3;
                jkRPlus = j * Const.k(FreqIndex) * RPlus;
                jkRMinus = j * Const.k(FreqIndex) * RMinus;
                e_jkRPlus = exp(-jkRPlus);
                e_jkRMinus = exp(-jkRMinus);
                G0Plus = (1 + jkRPlus) ./ R3Plus .* e_jkRPlus;
                G0Minus = (1 + jkRMinus) ./ R3Minus .* e_jkRMinus;
                G1Plus = (-1 - jkRPlus - jkRPlus.^2) ./ R3Plus .* e_jkRPlus;
                G1Minus = (-1 - jkRMinus - jkRMinus.^2) ./ R3Minus .* e_jkRMinus;
                G2Plus = (3 + 3 * jkRPlus + jkRPlus.^2) ./ RPlus.^5 .* e_jkRPlus;
                G2Minus = (3 + 3 * jkRMinus + jkRMinus.^2) ./ RMinus.^5 .* e_jkRMinus;
                CPlus = G2Plus .* (rPlus(:, 1) .* J(1, 1) + rPlus(:, 2) .* J(1, 2) + rPlus(:, 3) .* J(1, ...
                                                                                                      3));
                CMinus = G2Minus .* (rMinus(:, 1) .* J(2, 1) + rMinus(:, 2) .* J(2, 2) + rMinus(:, 3) .* ...
                                     J(2, 3));

                Hx = Hx + W(n, 4) * (rPlus(:, 3) .* J(1, 2) - rPlus(:, 2) .* J(1, 3)) .* G0Plus;
                Hx = Hx + W(n, 4) * (rMinus(:, 3) .* J(2, 2) - rMinus(:, 2) .* J(2, 3)) .* G0Minus;
                Hy = Hy + W(n, 4) * (rPlus(:, 1) .* J(1, 3) - rPlus(:, 3) .* J(1, 1)) .* G0Plus;
                Hy = Hy + W(n, 4) * (rMinus(:, 1) .* J(2, 3) - rMinus(:, 3) .* J(2, 1)) .* G0Minus;
                Hz = Hz + W(n, 4) * (rPlus(:, 2) .* J(1, 1) - rPlus(:, 1) .* J(1, 2)) .* G0Plus;
                Hz = Hz + W(n, 4) * (rMinus(:, 2) .* J(2, 1) - rMinus(:, 1) .* J(2, 2)) .* G0Minus;

                Ex = Ex + W(n, 4) * (G1Plus .* J(1, 1) + rPlus(:, 1) .* CPlus);
                Ex = Ex + W(n, 4) * (G1Minus .* J(2, 1) + rMinus(:, 1) .* CMinus);
                Ey = Ey + W(n, 4) * (G1Plus .* J(1, 2) + rPlus(:, 2) .* CPlus);
                Ey = Ey + W(n, 4) * (G1Minus .* J(2, 2) + rMinus(:, 2) .* CMinus);
                Ez = Ez + W(n, 4) * (G1Plus .* J(1, 3) + rPlus(:, 3) .* CPlus);
                Ez = Ez + W(n, 4) * (G1Minus .* J(2, 3) + rMinus(:, 3) .* CMinus);
            end
        end
        NearField.H = 0.5 * [Hx Hy Hz]; % 0.5 is because of quadrature rule
        NearField.E = 0.5 * [Ex Ey Ez];

        NearField.H = NearField.H / (4 * pi);
        NearField.E = -j * NearField.E / (4 * pi * Const.Omega(FreqIndex) * Const.Epsilon * Const.Epsilonr);
    end

    return
