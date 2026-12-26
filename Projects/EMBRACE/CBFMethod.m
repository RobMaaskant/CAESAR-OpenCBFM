function CBFMethod(plots)
    % CBFMETHOD Solve the finite EMBRACE array with one basis level.
    % This EMBRACE example builds on doctoral research conducted at
    % ASTRON, the Netherlands Institute for Radio Astronomy.
    % Click Run for figures, or call run_cbfm('CBFMethod', false) from OpenCBFM.

    if nargin == 0
        previous = path;
        cleanup = onCleanup(@() path(previous));
        addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));
        run_cbfm('CBFMethod', true);
        return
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
    Const.Freq = 1e9;

    % Parameters of Vivaldi element (EMBRACE)
    % Set the exponential flare rate.
    VivaldiParam.Ra = 10;
    % Set the opening of the tapered slot at the aperture in metres.
    VivaldiParam.Ha = 0.118;
    % Set the overall element width and the spacing within a tile in metres.
    VivaldiParam.W = 0.125;
    % Set the narrow slot width in metres.
    VivaldiParam.Wsl = 0.0015;
    % Set the element height in metres.
    VivaldiParam.H = 0.35;
    % Set the length between the cavity and the ground in metres.
    VivaldiParam.Lg = 0.015;
    % Choose the cavity outline used by BuildVivaldi.
    VivaldiParam.CavityShape = 'Square';
    % Specify the cavity dimension in metres.
    VivaldiParam.D = 0.026;
    % Set the length of the straight slot in metres.
    VivaldiParam.Ls = 0.015;
    % Set the height of the feed region in metres.
    VivaldiParam.PortHeight = 0.0015;
    % Set the feed distance from the cavity in metres.
    VivaldiParam.DistPortCavity = 0.005;
    % Specify the Vivaldi thickness parameter in metres.
    VivaldiParam.t = 0.001;
    % Set the interior mesh spacing for the Vivaldi in metres.
    VivaldiParam.CellSizeVivaldi = 0.019;
    % Set its boundary mesh spacing in metres.
    VivaldiParam.ResolutionBoundaryNodesVivaldi = 0.01;

    [Vivaldi, PortPosition, ResolutionBoundaryNodes, CellSize] = BuildVivaldi(VivaldiParam);
    zOffset = VivaldiParam.Ls + VivaldiParam.Lg + VivaldiParam.D;
    Vivaldi = [Vivaldi(:, 1:2) Vivaldi(:, 3) + zOffset Vivaldi(:, 4)];
    PortPosition = [PortPosition(:, [1 2]) PortPosition(:, 3) + zOffset];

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

    YposTiles = [-3:3].' * VivaldiParam.W * 4;
    YposTiles(YposTiles == 0) = []; % Only offsets, not [0 0 0] itself
    % Translate that block to every listed [x y z] position in metres.
    CBFM.Block(1).BlockArrayPositions = [0 0 0
                                         0 -VivaldiParam.W 0
                                         0 VivaldiParam.W 0];

    % Use characteristic basis functions when true and full MoM when false.
    Const.CBFMethod = true;
    % Define the local metal surfaces for a single representative block.
    CBFM.Block(1).Polygons = Vivaldi;
    for n = 1:length(YposTiles)
        % Append the three elements of this tile.
        CBFM.Block(1).BlockArrayPositions = [CBFM.Block(1).BlockArrayPositions
                                             0 YposTiles(n) 0
                                             0 -VivaldiParam.W + YposTiles(n) 0
                                             0 VivaldiParam.W + YposTiles(n) 0];
    end
    % Set the edge node spacing of the block polygons in metres.
    CBFM.Block(1).ResolutionBoundaryNodes = ResolutionBoundaryNodes;
    % Set the interior mesh spacing on the block in metres.
    CBFM.Block(1).CellSize = CellSize;
    % Locate feeds in the local coordinates of the block, before translation.
    CBFM.Block(1).Ports = PortPosition;
    % Retain modes with singular value above the largest divided by this value.
    CBFM.Threshold = 1e4;
    % Show the normalized singular values and the truncation level.
    CBFM.PlotSVSpectrum = false;
    % Show the local domains used to generate the characteristic basis.
    CBFM.ShowCBFBlocks = plots;
    % Display the first generated block current before basis compression.
    CBFM.ShowCBFCurrent = false;
    % Select 1 for a trapezoidal taper or 2 for a one-cell RWG overlap.
    CBFM.PostTaperFunctionType = 2;
    % Set the width of the trapezoidal transition in metres for type 1.
    CBFM.RadiusPostTaperFunction = 0;
    % Shift the transition into the overlap in metres, typically by half its width.
    CBFM.PostTaperOffset = 0;
    % Display the taper used to restrict currents to the block.
    CBFM.PlotTaper = false;
    % Set inverse ACA tolerance. A value of 1000 targets 0.001. Zero disables ACA.
    CBFM.SetTolACA = 1000;
    % Set the minimum block separation for ACA in wavelengths.
    CBFM.SetMinACABlockDist = 0.5;
    % Specify port drives in volts. An identity matrix excites one port at a time.
    CBFM.ExcitationField.Vin = eye(21);
    % Specify incident waves as [Etheta Ephi theta phi] in V/m and radians.
    CBFM.ExcitationField.PW = [];
    % Set the polar step in radians for the waves used to construct local modes.
    CBFM.PWSDeltaTheta = 0;
    % Set the azimuth step in radians for the local plane wave spectrum.
    CBFM.PWSDeltaPhi = 0;
    % Select the theta and phi polarizations of the training waves with two flags.
    CBFM.Polarizations = [1 0];
    % Supply custom training waves in the same four-column format as PW.
    CBFM.UserDefinedPWS = [];
    % Set the neighbourhood radius in metres for primary basis generation.
    CBFM.RadiusGeneratingPrimaryCBFs = VivaldiParam.W * 3;
    % Set the radius in metres for secondary currents induced by nearby blocks.
    CBFM.RadiusGeneratingSecondaryCBFs = 0;

    % Enable a second basis reduction on complete subarrays.
    Array.MLCBFM = false;
    % Set the polar sampling step in radians at the subarray level.
    Array.PWSDeltaTheta = 0;
    % Set the azimuth sampling step in radians at the subarray level.
    Array.PWSDeltaPhi = 0;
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
    RunPostProcessor(Const);

    % Estimate copper loss from the perfect-conductor current for port 1.
    cd(Const.OutputDirName);
    load('MeshOfEntireStructure', 'Geom', 'Mesh');
    ZGram = BuildGramMatrix(Geom, Mesh);
    load('EngineDataFreqNo1', 'I', 'Zant');
    cd('Temp');
    load('BlkDiagCBFsFreqNo1.mat', 'BlkDiagCBFs', 'RWGIndexListCBFs');
    JTemp = expandCurrents(BlkDiagCBFs, RWGIndexListCBFs, I.Transmit(:, 1), size(Mesh.RWG, 1));
    Sigma = 5e7; % Conductivity
    d = 1e-3; % Thickness
    Delta = sqrt(2 / (2 * pi * Const.Freq * Const.Mu * Sigma)); % Skindepth
    % Surface impedance
    Zs = (1 - j) / (2 * Sigma * Delta * tan((1 - j) * d / (2 * Delta)));
    ZIBC = Zs * ZGram;
    Pdiss = 1 / 2 * real(JTemp' * ZIBC * JTemp); % Dissipated power due to conductor losses
    Vvec = [1; zeros(20, 1)]; % Voltage excitation vector on the antenna ports
    Ivec = Zant \ Vvec; % Induced currents at the antenna ports
    Pacc = 1 / 2 * real(Ivec' * Vvec); % Total accepted input power by the antenna
    cd(Const.ProjectPath);
    eta_rad = (1 - Pdiss / Pacc) * 100;

    fprintf('Radiation efficiency at port 1: %.4f %%\n', eta_rad);

    if plots
        file = fullfile(Const.ProjectPath, Const.OutputDirName, 'EngineDataFreqNo1.mat');
        result = load(file, 'Zant');
        figure('Name', 'CBFMethod | Port impedances');
        semilogy(1:size(result.Zant, 1), abs(result.Zant(:, 1)), '.-');
        grid on;
        xlabel('Port index');
        ylabel('|Z(n, 1)| (ohm)');
        title('CBFMethod | First impedance column');
    end
end
