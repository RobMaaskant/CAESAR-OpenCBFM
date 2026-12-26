function Field = FarFieldCBFs(Const, Geom, Mesh, CBFM, J_CBFs, FreqCount, BlockNo)

    Mu = Const.Mu;
    Epsilon = Const.Epsilon;
    Freq = Const.Freq(FreqCount);
    k = Const.k(FreqCount);
    Theta = Const.Theta;
    Phi = Const.Phi;

    RWG = Mesh.RWG;
    l = Mesh.l;
    x = Geom.x;
    y = Geom.y;
    z = Geom.z;
    rc = Mesh.rc;

    Tol = 1e-12;

    if isfield(Const, 'InfGndPlane')
        InfGndPlane = Const.InfGndPlane;
        % Find half RWGs, used for Inf. ground plane connection
        ConRWGIndex = find(sum([abs(z(RWG(:, 2))) < Tol abs(z(RWG(:, 4))) < Tol], 2) == 2);
        % Connection triangles under the ground plane are obsolete, determine them, they are at the end
        % of the "tri" list
        if length(Mesh.GNDtriIndex) > 0
            ObsoleteTriangles = Mesh.GNDtriIndex;
        end
    else
        InfGndPlane = false;
    end

    clear Geom Mesh;

    [THETA, PHI] = ndgrid(Theta, Phi);
    ThetaColumn = reshape(THETA, size(THETA, 1) * size(THETA, 2), 1);
    PhiColumn = reshape(PHI, size(PHI, 1) * size(PHI, 2), 1);

    ObservationDirFarField = [cos(PhiColumn) .* sin(ThetaColumn) ...
                              sin(PhiColumn) .* sin(ThetaColumn) cos(ThetaColumn)];
    NumberOfObservationDir = size(ObservationDirFarField, 1);

    rCornerPlusSource = [x(RWG(:, 1)) y(RWG(:, 1)) z(RWG(:, 1))]; % Corner vertex T+ Source Triangle
    rCornerMinusSource = [x(RWG(:, 3)) y(RWG(:, 3)) z(RWG(:, 3))]; % Corner vertex T- Source Triangle
    rCentroidPlusRWG = ([x(RWG(:, 1)) y(RWG(:, 1)) z(RWG(:, 1))] + ...
                        [x(RWG(:, 2)) y(RWG(:, 2)) z(RWG(:, 2))] + ...
                        [x(RWG(:, 4)) y(RWG(:, 4)) z(RWG(:, 4))]) / 3;
    rCentroidMinusRWG = ([x(RWG(:, 2)) y(RWG(:, 2)) z(RWG(:, 2))] + ...
                         [x(RWG(:, 3)) y(RWG(:, 3)) z(RWG(:, 3))] + ...
                         [x(RWG(:, 4)) y(RWG(:, 4)) z(RWG(:, 4))]) / 3;
    TPlusSource = RWG(:, 5);
    TMinusSource = RWG(:, 6);
    RhoPlusSourceRWG = rc(TPlusSource, :) - rCornerPlusSource;
    RhoMinusSourceRWG = rCornerMinusSource - rc(TMinusSource, :);

    NumberOfCBFs = size(J_CBFs, 2);
    Display(Const, ' ');
    Display(Const, ['Computing ' num2str(NumberOfCBFs) ' CBF far-field patterns for block ' num2str(BlockNo) '...']);
    clear Const;
    % h=waitbar(0,'Computing far-field patterns...');
    for m = 1:NumberOfCBFs
        H = zeros(NumberOfObservationDir, 3);
        disp('');
        for n = 1:size(RWG, 1)
            if InfGndPlane
                rCentroidPlus = repmat(rCentroidPlusRWG(n, :), NumberOfObservationDir, 1);
                rCentroidPlusMirror = [rCentroidPlus(:, 1:2) -rCentroidPlus(:, 3)];
                rCentroidMinus = repmat(rCentroidMinusRWG(n, :), NumberOfObservationDir, 1);
                rCentroidMinusMirror = [rCentroidMinus(:, 1:2) -rCentroidMinus(:, 3)];
                G1 = exp(j * k .* sum(ObservationDirFarField .* rCentroidPlus, 2));
                G2 = exp(j * k .* sum(ObservationDirFarField .* rCentroidMinus, 2));
                G3 = exp(j * k .* sum(ObservationDirFarField .* rCentroidPlusMirror, 2));
                G4 = exp(j * k .* sum(ObservationDirFarField .* rCentroidMinusMirror, 2));
                RhoPlusSource = repmat(RhoPlusSourceRWG(n, :), NumberOfObservationDir, 1);
                RhoPlusSourceMirror = [RhoPlusSource(:, 1:2) -RhoPlusSource(:, 3)];
                RhoMinusSource = repmat(RhoMinusSourceRWG(n, :), NumberOfObservationDir, 1);
                RhoMinusSourceMirror = [RhoMinusSource(:, 1:2) -RhoMinusSource(:, 3)];
                % Is current RWG under test an Inf. Gnd Plane connection RWG?
                if sum(ConRWGIndex == n, 1) == 1
                    % Then, exclude T+ or T- triangle for integration
                    if sum(RWG(n, 5) == ObsoleteTriangles, 1) == 1
                        RhoPlusSource = RhoPlusSource * 0;
                        RhoPlusSourceMirror = RhoPlusSourceMirror * 0;
                    else
                        RhoMinusSource = RhoMinusSource * 0;
                        RhoMinusSourceMirror = RhoMinusSourceMirror * 0;
                    end
                end
                Temp = [RhoPlusSource(:, 1) .* G1 RhoPlusSource(:, 2) .* G1 RhoPlusSource(:, 3) .* G1] + ...
                    [RhoMinusSource(:, 1) .* G2 RhoMinusSource(:, 2) .* G2 RhoMinusSource(:, 3) .* G2] - ...
                    [RhoPlusSourceMirror(:, 1) .* G3 RhoPlusSourceMirror(:, 2) .* ...
                     G3 RhoPlusSourceMirror(:, 3) .* G3] - ...
                    [RhoMinusSourceMirror(:, 1) .* G4 RhoMinusSourceMirror(:, 2) .* ...
                     G4 RhoMinusSourceMirror(:, 3) .* G4];
            else
                rCentroidPlus = repmat(rCentroidPlusRWG(n, :), NumberOfObservationDir, 1);
                rCentroidMinus = repmat(rCentroidMinusRWG(n, :), NumberOfObservationDir, 1);
                G1 = exp(j * k .* sum(ObservationDirFarField .* rCentroidPlus, 2));
                G2 = exp(j * k .* sum(ObservationDirFarField .* rCentroidMinus, 2));
                RhoPlusSource = repmat(RhoPlusSourceRWG(n, :), NumberOfObservationDir, 1);
                RhoMinusSource = repmat(RhoMinusSourceRWG(n, :), NumberOfObservationDir, 1);
                Temp = [RhoPlusSource(:, 1) .* G1 RhoPlusSource(:, 2) .* G1 RhoPlusSource(:, 3) .* G1] + ...
                    [RhoMinusSource(:, 1) .* G2 RhoMinusSource(:, 2) .* G2 RhoMinusSource(:, 3) .* G2];
            end
            CurrentRWG = repmat(J_CBFs(n, m), NumberOfObservationDir, 1);
            CommonEdgeLength = repmat(l(n), NumberOfObservationDir, 1);
            Integral = VectorProduct(ObservationDirFarField, Temp);
            Temp = CurrentRWG .* CommonEdgeLength ./ 2;
            H = H + [Temp .* Integral(:, 1) Temp .* Integral(:, 2) Temp .* Integral(:, 3)];
        end

        H = -j * k * exp(-j * k) / (4 * pi) * H; % Distance is normalized to r=1
        E = sqrt(Mu / Epsilon) * VectorProduct(H, ObservationDirFarField);

        Field.E(:, :, :, m) = reshape(E, [size(THETA) 3]);
        Field.H(:, :, :, m) = reshape(H, [size(THETA) 3]);
        Field.THETA = THETA;
        Field.PHI = PHI;
        % waitbar(1/NumberOfCBFs*m);
    end
    % close(h);

    return
