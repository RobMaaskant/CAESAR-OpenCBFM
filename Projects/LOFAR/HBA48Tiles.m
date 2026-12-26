function HBA48Tiles(plots)
    % HBA48TILES Solve the 48-tile LOFAR station with finite ground screens.
    % This LOFAR example builds on doctoral research conducted at
    % ASTRON, the Netherlands Institute for Radio Astronomy.
    % Click Run for figures, or call run_cbfm('HBA48Tiles', false) from OpenCBFM.

    if nargin == 0
        previous = path;
        cleanup = onCleanup(@() path(previous));
        addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));
        run_cbfm('HBA48Tiles', true);
        return
    end

    % Name the directory for the mesh, solver log and frequency files.
    Const.OutputDirName = 'EM_Output';
    % Use the selected station run directory.
    Const.ProjectPath = pwd;

    % Set relative permeability. A value of 1 represents free space.
    Const.Mur = 1;
    % Set relative permittivity. A value of 1 represents free space.
    Const.Epsilonr = 1;
    % Set the analysis frequencies in Hz, as a row vector for a sweep.
    Const.Freq = 170e6;

    % Read the two arms and feed in millimetres. Column four identifies the polygon.
    Dipole = [-326 0 488 1
              -25 0 435 1
              -25 0 393 1
              -326 0 140 1
              -306 0 187 1
              -52 0 400 1
              -306 0 445 1
              -326 0 140 2
              -306 0 187 2
              -306 0 445 2
              -326 0 488 2
              326 0 488 3
              25 0 435 3
              25 0 393 3
              326 0 140 3
              306 0 187 3
              52 0 400 3
              306 0 445 3
              326 0 140 4
              306 0 187 4
              306 0 445 4
              326 0 488 4
              -25 0 430 5
              -25 0 435 5
              25 0 435 5
              25 0 430 5];

    Geom.Polygons = [Dipole(:, 1) * 1e-3 Dipole(:, 2) * 1e-3 Dipole(:, 3) * 1e-3 Dipole(:, 4)];
    % Rotate the second polarization and raise it by 10 mm.
    Geom.Polygons = [Geom.Polygons; Dipole(:, 2) * 1e-3 Dipole(:, 1) * 1e-3 (Dipole(:, 3) + 10) * ...
                     1e-3 Dipole(:, 4) + Geom.Polygons(end, end)];
    % Ground plane
    Geom.Polygons = [Geom.Polygons; -0.625 -0.625 0 11; -0.625 0.625 0 11; 0.625 0.625 0 11; ...
                     0.625 -0.625 0 11];
    % Give one feed centre [x y z] in metres per port.
    Geom.Ports = [0 0 432.5
                  0 0 442.5] .* 1e-3;

    % Enable the infinite PEC plane at z = 0. Disable it for explicit screens.
    Const.InfGndPlane = false;

    % Supply [conductivity in S/m, thickness in m]. Empty uses a perfect conductor.
    Const.MetalProperties = [];
    % Request the conductor loss calculation when material data are present.
    Const.RadiationEfficiency = false;

    % Set the boundary spacing in metres, either globally or per polygon.
    Geom.ResolutionBoundaryNodes = [0.025 0.025 0.025 0.025 0.025 0.025 0.025 0.025 0.025 0.025 0.1];
    % Set the target spacing of interior mesh nodes in metres.
    Mesh.CellSize = [10 10 10 10 10 10 10 10 10 10 0.1];

    % Specify full MoM voltages. Each row is a drive and each column a port.
    ExcitationField.Vin = [];
    % Set full MoM illumination as [Etheta Ephi theta phi] in V/m and radians.
    ExcitationField.PW = [];

    % Compute far fields for the requested excitations.
    Const.FarField = false;
    % Display the computed voltage patterns when plotting is enabled.
    Const.PlotPatterns = false;
    % Sample the polar angle from the positive z axis in radians.
    Const.Theta = [0:2 * pi / 360 * 2.5:pi]';
    % Sample azimuth about the z axis in radians.
    Const.Phi = [0:2 * pi / 360 * 5:2 * pi]';
    % Select solved frequencies in Hz for pattern display.
    Const.FreqVoltageGainPatterns = Const.Freq;

    % Request near fields for the direct MoM solution.
    Const.NearField = false;
    % List observation points as rows of [x y z] in metres.
    Const.NearFieldPoints = [];
    % Choose frequencies in Hz at which to evaluate near fields.
    Const.FreqNearField = [];

    % Display the surface current magnitude for the first excitation.
    Const.ShowCurrents = plots;
    % Select the frequencies in Hz for current plots.
    Const.FreqCurrentPlots = Const.Freq;

    % Request port impedance plots for a frequency sweep.
    Const.PlotImpedances = false;
    % Estimate and display the condition number of the system matrix.
    Const.DisplayConditionNumber = false;
    % Select the direct linear solver.
    Const.GaussianElimination = true;

    dT = 0.15; % distance between the Tiles
    de = 1.25; % distance between the elements
    Tl = 5; % the tile length
    [X, Y] = ComputeElementPositions_48Tiles(dT, de, Tl);

    % ------ CBFM will be used here ------
    % Use characteristic basis functions when true and full MoM when false.
    Const.CBFMethod = true;
    % Define the local metal surfaces for a single representative block.
    CBFM.Block(1).Polygons = Geom.Polygons;
    % Translate that block to every listed [x y z] position in metres.
    CBFM.Block(1).BlockArrayPositions = [X Y zeros(length(X), 1)];
    % Set the edge node spacing of the block polygons in metres.
    CBFM.Block(1).ResolutionBoundaryNodes = Geom.ResolutionBoundaryNodes.';
    % Set the interior mesh spacing on the block in metres.
    CBFM.Block(1).CellSize = Mesh.CellSize.';
    % Locate feeds in the local coordinates of the block, before translation.
    CBFM.Block(1).Ports = Geom.Ports;

    % Retain modes with singular value above the largest divided by this value.
    CBFM.Threshold = 100;
    % Retain both quadratures of each selected current. The station uses a
    % reciprocal projection, so its retained space must contain conjugates.
    CBFM.RealBasis = true;
    % Show the normalized singular values and the truncation level.
    CBFM.PlotSVSpectrum = false;
    % Show the local domains used to generate the characteristic basis.
    CBFM.ShowCBFBlocks = plots;
    % Display the first generated block current before basis compression.
    CBFM.ShowCBFCurrent = plots;

    % Select 1 for a trapezoidal taper or 2 for a one-cell RWG overlap.
    CBFM.PostTaperFunctionType = 1;
    % Set the width of the trapezoidal transition in metres for type 1.
    CBFM.RadiusPostTaperFunction = 0.299 * 2;
    % Shift the transition into the overlap in metres, typically by half its width.
    CBFM.PostTaperOffset = 0.299;
    % Display the taper used to restrict currents to the block.
    CBFM.PlotTaper = false;

    % Set inverse ACA tolerance. A value of 1000 targets 0.001. Zero disables ACA.
    % Cancellation in the port projection amplifies some block errors.
    % Use a tighter ACA stopping tolerance for this dual-polarized station.
    CBFM.SetTolACA = 1e6;
    % Set the minimum block separation for ACA in wavelengths.
    CBFM.SetMinACABlockDist = 0.5;
    % Specify port drives in volts. An identity matrix excites one port at a time.
    CBFM.ExcitationField.Vin = zeros(1, 2 .* 768);
    % Drive one polarization of the 16 elements on the first tile.
    CBFM.ExcitationField.Vin(1:2:31) = 1;
    % Specify incident waves as [Etheta Ephi theta phi] in V/m and radians.
    CBFM.ExcitationField.PW = [];

    % Set the polar step in radians for the waves used to construct local modes.
    CBFM.PWSDeltaTheta = 0;
    % Set the azimuth step in radians for the local plane wave spectrum.
    CBFM.PWSDeltaPhi = 0;
    % Select the theta and phi polarizations of the training waves with two flags.
    CBFM.Polarizations = [1 1];

    % Supply custom training waves in the same four-column format as PW.
    CBFM.UserDefinedPWS = [];

    % Set the neighbourhood radius in metres for primary basis generation.
    CBFM.RadiusGeneratingPrimaryCBFs = 0;
    % Set the radius in metres for secondary currents induced by nearby blocks.
    CBFM.RadiusGeneratingSecondaryCBFs = 0;

    % Enable a second basis reduction on complete subarrays.
    Array.MLCBFM = false;
    % Set the polar sampling step in radians at the subarray level.
    Array.PWSDeltaTheta = [];
    % Set the azimuth sampling step in radians at the subarray level.
    Array.PWSDeltaPhi = [];
    % Select the two training polarizations at the subarray level.
    Array.Polarizations = [];
    % Set the radius in metres for secondary subarray modes.
    Array.RadiusGeneratingSecondaryCBFs = [];
    % List translated subarrays in metres. Exclude the central copy at the origin.
    Array.SubarrayOffsetPositions = [];
    % Specify [theta phi] in radians for phase steering. [0 0] means broadside.
    Array.ScanAngle = [];

    % Build the geometry, mesh and block connectivity.
    Const.RunPreProcessor = true;
    % Display the triangulated conductor surfaces.
    Const.ShowMeshedGeometry = plots;
    % Assemble and solve the system for each frequency.
    Const.RunEngine = true;
    % Recover currents, fields and requested plots from the saved solutions.
    Const.RunPostProcessor = true;

    % Mesh the structure, solve the frequency points and display selected results.
    checkpoint = fullfile(Const.ProjectPath, 'station.mat');
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    signature = stationCheckpoint('signature', root);
    if isfile(checkpoint)
        state = load(checkpoint);
        assert(isequal(state.signature, signature), 'Station inputs have changed.');
        stationCheckpoint('restore', Const.ProjectPath, state);
        Const.RunPreProcessor = false;
        fields = {'EqualBlocks', 'NeighboringBlocks', 'TotalNumberOfBlocks', ...
                  'CBFBlocks', 'PrimaryBlocks', 'SecondaryBlocks'};
        for k = 1:numel(fields)
            CBFM.(fields{k}) = state.CBFM.(fields{k});
        end
        Display(Const, 'Resuming from verified station mesh.');
    end
    [Const, CBFM] = RunPreProcessor(Geom, Mesh, Const, ExcitationField, CBFM, Array);
    if Const.RunPreProcessor
        stationCheckpoint('initialize', Const.ProjectPath, signature, CBFM);
    end
    Const.StationCheckpoint = true;
    stationCheckpoint('memory', Const.ProjectPath, 'MATLAB start');
    RunEMSimulator(Const, CBFM, ExcitationField, Array);
    RunPostProcessor(Const);
    stationCheckpoint('memory', Const.ProjectPath, 'MATLAB end');
    stationCheckpoint('complete', Const.ProjectPath);

    if plots
        file = fullfile(Const.ProjectPath, Const.OutputDirName, 'EngineDataFreqNo1.mat');
        result = load(file, 'Zant');
        figure('Name', 'HBA48Tiles | Port impedances');
        semilogy(1:size(result.Zant, 1), abs(result.Zant(:, 1)), '.-');
        grid on;
        xlabel('Port index');
        ylabel('|Z(n, 1)| (ohm)');
        title('HBA48Tiles | First impedance column');
    end
end
