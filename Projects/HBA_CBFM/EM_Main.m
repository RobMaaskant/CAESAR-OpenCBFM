function EM_Main(plots, elementCount)
    % EM_MAIN Solve a dual-polarized line array.
    % Click Run for figures, or call run_cbfm('HBA_CBFM', false) from OpenCBFM.

    if nargin == 0
        previous = path;
        cleanup = onCleanup(@() path(previous));
        addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));
        run_cbfm('HBA_CBFM', true);
        return
    end

    if nargin < 2
        elementCount = 11;
    end

    % Name the directory for the mesh, solver log and frequency files.
    Const.OutputDirName = 'EM_Output';
    % Use the fresh run directory as the working directory.
    Const.ProjectPath = pwd;

    % Set relative permeability. A value of 1 represents free space.
    Const.Mur = 1;
    % Set relative permittivity. A value of 1 represents free space.
    Const.Epsilonr = 1;
    % Set the analysis frequencies in Hz, as a row vector for a sweep.
    Const.Freq = [150e6];

    % Specify vertices as [x y z polygonID] in metres. Empty uses block geometry.
    Geom.Polygons = [];

    % Enable the infinite PEC plane at z = 0. Disable it for explicit screens.
    Const.InfGndPlane = true;

    % Supply [conductivity in S/m, thickness in m]. Empty uses a perfect conductor.
    Const.MetalProperties = [];
    % Request the conductor loss calculation when material data are present.
    Const.RadiationEfficiency = false;

    % Set the boundary spacing in metres, either globally or per polygon.
    Geom.ResolutionBoundaryNodes = [];
    % Set the target spacing of interior mesh nodes in metres.
    Mesh.CellSize = [];

    % Give one feed centre [x y z] in metres per port.
    Geom.Ports = [];

    % Specify full MoM voltages. Each row is a drive and each column a port.
    ExcitationField.Vin = [];
    % Set full MoM illumination as [Etheta Ephi theta phi] in V/m and radians.
    ExcitationField.PW = [];

    % Compute far fields for the requested excitations.
    Const.FarField = true;
    % Display the computed voltage patterns when plotting is enabled.
    Const.PlotPatterns = plots;
    % Sample the polar angle from the positive z axis in radians.
    Const.Theta = [0:2 * pi / 360 * 5:pi]';
    % Sample azimuth about the z axis in radians.
    Const.Phi = [0:2 * pi / 360 * 5:2 * pi]';
    % Select solved frequencies in Hz for pattern display.
    Const.FreqVoltageGainPatterns = Const.Freq;

    % Request near fields for the direct MoM solution.
    Const.NearField = false;
    % List observation points as rows of [x y z] in metres.
    Const.NearFieldPoints = [];
    % Choose frequencies in Hz at which to evaluate near fields.
    Const.FreqNearField = Const.Freq;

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

    % Use characteristic basis functions when true and full MoM when false.
    Const.CBFMethod = true;
    custom = isstruct(elementCount);
    if custom
        [CBFM.Block, xy] = aperture_geometry(elementCount.kind, elementCount.radius);
        portCount = size(xy, 1);
        % A dense array supports nearly nonradiating combinations of feeds.
        % Resolve small radiation resistance before the reciprocal projection.
        if strcmp(elementCount.kind, 'denseLoops')
            Const.ReciprocalQuadrature = true;
            CBFM.RealBasis = true;
        end
        Const.FarField = false;
        Const.FreqVoltageGainPatterns = [];
    else
        if isscalar(elementCount)
            Distance = 0.8;
            half = (elementCount - 1) / 2;
            sites = [0, -(1:half), 1:half].';
            positions = [Distance * sites, zeros(elementCount, 2)];
        else
            % One row per site, with both polarizations in the same orientation.
            positions = [elementCount, zeros(size(elementCount, 1), 1)];
            elementCount = size(positions, 1);
        end
        % Define the local metal surfaces for a single representative block.
        CBFM.Block(1).Polygons = Read3DT(fullfile(fileparts(mfilename('fullpath')), 'HBA_DualPolElement.3dt'));
        % Translate that block to every listed [x y z] position in metres.
        CBFM.Block(1).BlockArrayPositions = positions;
        % Set the edge node spacing of the block polygons in metres.
        CBFM.Block(1).ResolutionBoundaryNodes = 0.0423;
        % Set the interior mesh spacing on the block in metres.
        CBFM.Block(1).CellSize = 0.0423;
        % Locate feeds in the local coordinates of the block, before translation.
        CBFM.Block(1).Ports = [0 0 0.4475
                               0 0 0.4575];
        portCount = 2 * elementCount;
    end
    % Retain modes with singular value above the largest divided by this value.
    CBFM.Threshold = 25000;
    % Show the normalized singular values and the truncation level.
    CBFM.PlotSVSpectrum = plots;
    % Show the local domains used to generate the characteristic basis.
    CBFM.ShowCBFBlocks = plots;
    % Display the first generated block current before basis compression.
    CBFM.ShowCBFCurrent = plots;
    % Select 1 for a trapezoidal taper or 2 for a one-cell RWG overlap.
    CBFM.PostTaperFunctionType = 2;
    % Set the width of the trapezoidal transition in metres for type 1.
    CBFM.RadiusPostTaperFunction = 0;
    % Shift the transition into the overlap in metres, typically by half its width.
    CBFM.PostTaperOffset = 0;
    % Display the taper used to restrict currents to the block.
    CBFM.PlotTaper = false;
    % Evaluate the inter-element interactions directly for this small array.
    CBFM.SetTolACA = 0;
    % Set the minimum block separation for ACA in wavelengths.
    CBFM.SetMinACABlockDist = 0.5;
    % Specify port drives in volts. An identity matrix excites one port at a time.
    CBFM.ExcitationField.Vin = eye(portCount);
    % Specify incident waves as [Etheta Ephi theta phi] in V/m and radians.
    CBFM.ExcitationField.PW = [];
    % Set the polar step in radians for the waves used to construct local modes.
    CBFM.PWSDeltaTheta = pi / 6;
    % Set the azimuth step in radians for the local plane wave spectrum.
    CBFM.PWSDeltaPhi = pi / 6;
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
    [Const, CBFM] = RunPreProcessor(Geom, Mesh, Const, ExcitationField, CBFM, Array);
    RunEMSimulator(Const, CBFM, ExcitationField, Array);
    if custom, return; end
    RunPostProcessor(Const);

    if plots
        file = fullfile(Const.ProjectPath, Const.OutputDirName, 'EngineDataFreqNo1.mat');
        result = load(file, 'Zant');
        figure('Name', 'EM_Main | Port impedances');
        semilogy(1:size(result.Zant, 1), abs(result.Zant(:, 1)), '.-');
        grid on;
        xlabel('Port index');
        ylabel('|Z(n, 1)| (ohm)');
        title('HBA CBFM | First impedance column');
    end
end
