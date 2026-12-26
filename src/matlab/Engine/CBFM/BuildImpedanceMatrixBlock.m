function [ZBlock, ZIBC] = ...
    BuildImpedanceMatrixBlock(Const, Geom, Mesh, SourceRWGs, ObservationRWGs, FreqCount, ScanAngle, ...
                              ImageOffsetPositions, TolACA)
    % BuildImpedanceMatrixBlock  Assemble one impedance block for two sets of RWG basis functions.

    % Material properties and frequency.
    Freq = Const.Freq(FreqCount);
    Mur = Const.Mur;
    Epsr = Const.Epsilonr;
    InfGND = Const.InfGndPlane;
    Zs = Mesh.Zs;

    % Geometry and native indices.
    Nodes = [Geom.x Geom.y Geom.z];
    Tris = uint32(Mesh.tri);
    RWGs = uint32(Mesh.RWG);
    ObservationRWGs = uint32(ObservationRWGs);
    SourceRWGs = uint32(SourceRWGs);

    % Configure the native solver for one block.
    CBFMethod = false;
    MLCBFM = false;
    CompressBlocks = false;
    NoOfUpperTriMoMBlocks = uint32(1.0);
    TotNoOfMoMBlocks = uint32(1.0);
    NoOfUnitCellRWGs = uint32(1.0);
    RadiationEfficiency = Const.RadiationEfficiency;
    ZIBC = [];

    UseSymmetryReducedMoMMatrix = false;
    if TolACA > 0
        UseACA = true;
    else
        UseACA = false;
    end

    % Integrate ordered PEC reactions directly in the MATLAB output buffer.
    % Image arrays, ACA and surface impedance retain their native worker path.
    if isempty(ImageOffsetPositions) && TolACA == 0 && ~RadiationEfficiency && ...
            ~any(Zs(:)) && ~strcmp(matrixStorage(), 'files')
        assert(exist('pecTile', 'file') == 3, 'Run CompileAll to build pecTile.');
        mu = (4 * pi * 1e-7) * Mur;
        epsMedium = (1 / (36 * pi * 1e9)) * Epsr;
        omega = 2 * pi * Freq;
        k = omega * sqrt(mu * epsMedium);
        rows = pecSupport(Nodes, Tris, RWGs);
        reciprocal = isfield(Const, 'ReciprocalQuadrature') && Const.ReciprocalQuadrature;
        ZBlock = pecTile(rows(ObservationRWGs, :), rows(SourceRWGs, :), ...
                         k, omega * mu / k, logical(InfGND), reciprocal);
        assert(all(isfinite(ZBlock), 'all'), 'Nonfinite PEC impedance.');
        cd(Const.ProjectPath);
        return
    end

    % Write the inputs and discard any previous result.
    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    save('SimData.mat', 'Freq', 'Mur', 'Epsr', 'InfGND', 'Zs', ...
         'RadiationEfficiency', 'Nodes', 'Tris', 'RWGs', 'UseSymmetryReducedMoMMatrix', ...
         'CBFMethod', 'MLCBFM', 'NoOfUpperTriMoMBlocks', 'TotNoOfMoMBlocks', 'CompressBlocks', ...
         'ImageOffsetPositions', 'ScanAngle', 'NoOfUnitCellRWGs');
    save('RWGsBlock1.mat', 'ObservationRWGs', 'SourceRWGs', 'TolACA', 'UseACA');
    if exist('Z1.mat')
        delete('Z1.mat');
    end

    % Assemble the block and validate its dimensions.
    result = 'Z1.mat';
    if isfield(Const, 'StationCheckpoint') && ~RadiationEfficiency
        result = stationCheckpoint('assembly', pwd);
    end
    if strcmp(result, 'Z1.mat')
        runNative('buildmomblock', 'SimData.mat', Const);
    end
    load(result, 'ZBlock');
    assert(isequal(size(ZBlock), [numel(ObservationRWGs), numel(SourceRWGs)]), ...
           'Unexpected impedance matrix dimensions.');
    assert(all(isfinite(ZBlock(:))), 'Nonfinite impedance. Check triangle areas and RWG geometry.');

    % Recover the sparse impedance contribution for conductor losses.
    if RadiationEfficiency
        load('ZIBC.mat', 'ZIBC');
        ZIBC(min(find(ZIBC(:, 3) == 0)):end, :) = [];
        ZIBC = sparse(ZIBC(:, 1), ZIBC(:, 2), ZIBC(:, 3));
    end
    cd(Const.ProjectPath);

    return
