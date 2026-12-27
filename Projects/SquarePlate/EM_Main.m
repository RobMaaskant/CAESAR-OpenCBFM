function EM_Main(plots, refinement)
    % EM_MAIN Compare reduced and full currents on a square plate.
    % Click Run for figures, or call run_cbfm('SquarePlate', false) from OpenCBFM.

    if nargin == 0
        previous = path;
        cleanup = onCleanup(@() path(previous));
        addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));
        run_cbfm('SquarePlate', true);
        return
    end

    if nargin < 2, refinement = 1; end
    spacing = 0.05 / refinement;
    % Sample identical positions on the same side of each RWG interface.
    cut = linspace(-0.5, 0.5, 41).';
    cut(2:end - 1) = cut(2:end - 1) + 1e-8;

    % Name the directory for the mesh, solver log and frequency files.
    Const.OutputDirName = 'EM_Output';
    % Use the fresh run directory as the working directory.
    Const.ProjectPath = pwd;

    % Set relative permeability. A value of 1 represents free space.
    Const.Mur = 1;
    % Set relative permittivity. A value of 1 represents free space.
    Const.Epsilonr = 1;
    % Set the analysis frequencies in Hz, as a row vector for a sweep.
    Const.Freq = 300e6;

    % Specify vertices as [x y z polygonID] in metres. Empty uses block geometry.
    Geom.Polygons = [];

    % Enable the infinite PEC plane at z = 0. Disable it for explicit screens.
    Const.InfGndPlane = false;

    % Supply [conductivity in S/m, thickness in m]. Empty uses a perfect conductor.
    Const.MetalProperties = [];
    % Request the conductor loss calculation when material data are present.
    Const.RadiationEfficiency = false;

    % Set the boundary spacing in metres, either globally or per polygon.
    Geom.ResolutionBoundaryNodes = spacing;
    % Set the target spacing of interior mesh nodes in metres.
    Mesh.CellSize = spacing;

    % Give one feed centre [x y z] in metres per port.
    Geom.Ports = [];

    % Specify full MoM voltages. Each row is a drive and each column a port.
    ExcitationField.Vin = [];
    % Set full MoM illumination as [Etheta Ephi theta phi] in V/m and radians.
    ExcitationField.PW = [1 0 0 0];

    % Compute far fields for the requested excitations.
    Const.FarField = false;
    % Display the computed voltage patterns when plotting is enabled.
    Const.PlotPatterns = false;
    % Sample the polar angle from the positive z axis in radians.
    Const.Theta = [0:2 * pi / 360 * 5:pi]';
    % Sample azimuth about the z axis in radians.
    Const.Phi = [0:2 * pi / 360 * 5:2 * pi]';
    % Select solved frequencies in Hz for pattern display.
    Const.FreqVoltageGainPatterns = [];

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
    % Define the local metal surfaces for a single representative block.
    CBFM.Block(1).Polygons = [-0.25 -0.25 0 1
                              -0.25 0.25 0 1
                              0.25 0.25 0 1
                              0.25 -0.25 0 1];
    % Translate that block to every listed [x y z] position in metres.
    CBFM.Block(1).BlockArrayPositions = [-0.25 -0.25 0
                                         -0.25 0.25 0
                                         0.25 0.25 0
                                         0.25 -0.25 0];
    % Set the edge node spacing of the block polygons in metres.
    CBFM.Block(1).ResolutionBoundaryNodes = spacing;
    % Set the interior mesh spacing on the block in metres.
    CBFM.Block(1).CellSize = spacing;
    % Locate feeds in the local coordinates of the block, before translation.
    CBFM.Block(1).Ports = [];
    % Retain modes with singular value above the largest divided by this value.
    CBFM.Threshold = 100;
    % Show the normalized singular values and the truncation level.
    CBFM.PlotSVSpectrum = plots;

    % Show the local domains used to generate the characteristic basis.
    CBFM.ShowCBFBlocks = false;
    % Display the first generated block current before basis compression.
    CBFM.ShowCBFCurrent = plots;
    % Select 1 for a trapezoidal taper or 2 for a one-cell RWG overlap.
    CBFM.PostTaperFunctionType = 2;
    % Set the width of the trapezoidal transition in metres for type 1.
    CBFM.RadiusPostTaperFunction = 0;
    % Shift the transition into the overlap in metres, typically by half its width.
    CBFM.PostTaperOffset = 0;
    % Display the taper used to restrict currents to the block.
    CBFM.PlotTaper = plots;
    % Set inverse ACA tolerance. A value of 1000 targets 0.001. Zero disables ACA.
    CBFM.SetTolACA = 100;
    % Set the minimum block separation for ACA in wavelengths.
    CBFM.SetMinACABlockDist = 10;
    % Specify port drives in volts. An identity matrix excites one port at a time.
    CBFM.ExcitationField.Vin = [];
    % Specify incident waves as [Etheta Ephi theta phi] in V/m and radians.
    CBFM.ExcitationField.PW = [1 0 0 0];
    % Set the polar step in radians for the waves used to construct local modes.
    CBFM.PWSDeltaTheta = pi / 180 * 10;
    % Set the azimuth step in radians for the local plane wave spectrum.
    CBFM.PWSDeltaPhi = pi / 180 * 10;
    % Select the theta and phi polarizations of the training waves with two flags.
    CBFM.Polarizations = [1 0];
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
    RunPostProcessor(Const);

    cd(Const.OutputDirName);
    load('EngineDataFreqNo1.mat', 'I');
    load('MeshOfEntireStructure.mat', 'Geom', 'Mesh');
    cd ..;

    X = cut;
    SampleNodes = zeros(length(X), 3);
    SampleNodes(:, 1) = X;
    SampleNodes(:, 2) = 2e-8;

    cd(Const.ProjectPath);
    cd([Const.OutputDirName '/Temp']);
    load('BlkDiagCBFsFreqNo1.mat', 'BlkDiagCBFs', 'RWGIndexListCBFs');
    cd(Const.ProjectPath);
    % Expand the reduced coefficients before sampling the physical current.
    Jvec = expandCurrents(BlkDiagCBFs, RWGIndexListCBFs, I.Receive, size(Mesh.RWG, 1));
    save('plate_reduced.mat', 'Jvec', 'I');

    [traceAxis, traceReduced] = plate_interface_trace(Geom, Mesh, Jvec, spacing);
    Japprox1 = GetSurfaceCurrentAtNodes(Geom, Mesh, Jvec, SampleNodes);
    if plots
        figure('Name', 'SquarePlate | CBFM');
        hold on;
        plot(traceAxis, abs(traceReduced(1:numel(traceAxis), 1)) * 120 * pi, '-o', 'LineWidth', 2);
    end

    Y = cut;
    SampleNodes = zeros(length(Y), 3);
    SampleNodes(:, 2) = Y;
    SampleNodes(:, 1) = 2e-8;
    Japprox2 = GetSurfaceCurrentAtNodes(Geom, Mesh, Jvec, SampleNodes);
    if plots
        plot(traceAxis, abs(traceReduced(numel(traceAxis) + 1:end, 1)) * 120 * pi, '-o', 'LineWidth', 2);
        legend('x cut', 'y cut', 'Location', 'best');
        grid on;
        xlabel('Position along cut (m)', 'FontSize', 12, 'FontWeight', 'bold');
        ylabel('|J_{x}|/|H^{i}|', 'FontSize', 12, 'FontWeight', 'bold');
        xlim([-0.5 0.5]);
        ylim([0 12.5]);
        set(gca, 'FontSize', 12);
        set(gca, 'FontWeight', 'bold');
    end

    % Full MoM reference run.
    % Name the directory for the mesh, solver log and frequency files.
    Const.OutputDirName = 'EM_Output';
    % Use the fresh run directory as the working directory.
    Const.ProjectPath = pwd;

    % Set relative permeability. A value of 1 represents free space.
    Const.Mur = 1;
    % Set relative permittivity. A value of 1 represents free space.
    Const.Epsilonr = 1;
    % Set the analysis frequencies in Hz, as a row vector for a sweep.
    Const.Freq = 300e6;

    % Specify vertices as [x y z polygonID] in metres. Empty uses block geometry.
    Geom.Polygons = [];

    % Enable the infinite PEC plane at z = 0. Disable it for explicit screens.
    Const.InfGndPlane = false;

    % Supply [conductivity in S/m, thickness in m]. Empty uses a perfect conductor.
    Const.MetalProperties = [];  % Conductivity and thickness
    % Request the conductor loss calculation when material data are present.
    Const.RadiationEfficiency = false;

    % Set the boundary spacing in metres, either globally or per polygon.
    Geom.ResolutionBoundaryNodes = spacing;
    % Set the target spacing of interior mesh nodes in metres.
    Mesh.CellSize = spacing;

    % Give one feed centre [x y z] in metres per port.
    Geom.Ports = [];

    % Specify full MoM voltages. Each row is a drive and each column a port.
    ExcitationField.Vin = [];
    % Set full MoM illumination as [Etheta Ephi theta phi] in V/m and radians.
    ExcitationField.PW = [1 0 0 0];

    % Compute far fields for the requested excitations.
    Const.FarField = false;
    % Display the computed voltage patterns when plotting is enabled.
    Const.PlotPatterns = false;
    % Sample the polar angle from the positive z axis in radians.
    Const.Theta = [0:2 * pi / 360 * 5:pi]';
    % Sample azimuth about the z axis in radians.
    Const.Phi = [0:2 * pi / 360 * 5:2 * pi]';
    % Select solved frequencies in Hz for pattern display.
    Const.FreqVoltageGainPatterns = [];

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

    % Reference calculation on the same square using the full RWG basis.
    % Use characteristic basis functions when true and full MoM when false.
    Const.CBFMethod = false;
    % Define the local metal surfaces for a single representative block.
    CBFM.Block(1).Polygons = [];
    % Translate that block to every listed [x y z] position in metres.
    CBFM.Block(1).BlockArrayPositions = [];
    % Set the edge node spacing of the block polygons in metres.
    CBFM.Block(1).ResolutionBoundaryNodes = [];
    % Set the interior mesh spacing on the block in metres.
    CBFM.Block(1).CellSize = [];
    % Locate feeds in the local coordinates of the block, before translation.
    CBFM.Block(1).Ports = [];
    % Retain modes with singular value above the largest divided by this value.
    CBFM.Threshold = [];
    % Show the normalized singular values and the truncation level.
    CBFM.PlotSVSpectrum = false;

    % Show the local domains used to generate the characteristic basis.
    CBFM.ShowCBFBlocks = false;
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
    CBFM.SetTolACA = 0;
    % Set the minimum block separation for ACA in wavelengths.
    CBFM.SetMinACABlockDist = 0;
    % Specify port drives in volts. An identity matrix excites one port at a time.
    CBFM.ExcitationField.Vin = [];
    % Specify incident waves as [Etheta Ephi theta phi] in V/m and radians.
    CBFM.ExcitationField.PW = [];
    % Set the polar step in radians for the waves used to construct local modes.
    CBFM.PWSDeltaTheta = [];
    % Set the azimuth step in radians for the local plane wave spectrum.
    CBFM.PWSDeltaPhi = [];
    % Select the theta and phi polarizations of the training waves with two flags.
    CBFM.Polarizations = [];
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
    Const.RunPreProcessor = false;
    % Display the triangulated conductor surfaces.
    Const.ShowMeshedGeometry = false;
    % Assemble and solve the system for each frequency.
    Const.RunEngine = true;
    % Recover currents, fields and requested plots from the saved solutions.
    Const.RunPostProcessor = true;

    % Mesh the structure, solve the frequency points and display selected results.
    [Const, CBFM] = RunPreProcessor(Geom, Mesh, Const, ExcitationField, CBFM, Array);
    RunEMSimulator(Const, CBFM, ExcitationField, Array);
    RunPostProcessor(Const);

    cd(Const.OutputDirName);
    load('EngineDataFreqNo1.mat', 'I');
    load('MeshOfEntireStructure.mat', 'Geom', 'Mesh');
    cd ..;

    X = cut;
    SampleNodes = zeros(length(X), 3);
    SampleNodes(:, 1) = X;
    SampleNodes(:, 2) = 2e-8;
    [traceAxis, traceDirect] = plate_interface_trace(Geom, Mesh, I.Receive, spacing);
    Jtrue1 = GetSurfaceCurrentAtNodes(Geom, Mesh, I.Receive, SampleNodes);
    if plots
        figure('Name', 'SquarePlate | Full MoM');
        hold on;
        plot(traceAxis, abs(traceDirect(1:numel(traceAxis), 1)) * 120 * pi, '-o', 'LineWidth', 2);
    end

    Y = cut;
    SampleNodes = zeros(length(Y), 3);
    SampleNodes(:, 2) = Y;
    SampleNodes(:, 1) = 2e-8;
    Jtrue2 = GetSurfaceCurrentAtNodes(Geom, Mesh, I.Receive, SampleNodes);
    if plots
        plot(traceAxis, abs(traceDirect(numel(traceAxis) + 1:end, 1)) * 120 * pi, '-o', 'LineWidth', 2);
        legend('x cut', 'y cut', 'Location', 'best');
        grid on;
        xlabel('Position along cut (m)', 'FontSize', 12, 'FontWeight', 'bold');
        ylabel('|J_{x}|/|H^{i}|', 'FontSize', 12, 'FontWeight', 'bold');
        xlim([-0.5 0.5]);
        ylim([0 12.5]);
        set(gca, 'FontSize', 12);
        set(gca, 'FontWeight', 'bold');
    end

    Jtrue = [Jtrue1; Jtrue2];
    Japprox = [Japprox1; Japprox2];

    % Report the squared relative error as a percentage.
    relative = norm(Jtrue - Japprox, 'fro') / norm(Jtrue, 'fro');
    squaredPercent = 100 * relative^2;
    fprintf('Surface current cuts, relative L2 %.5g, squared error %.5g %%\n', relative, squaredPercent);
    rwg = size(Mesh.RWG, 1);
    coeffError = norm(Jvec - I.Receive) / norm(I.Receive);
    traceError = norm(traceDirect - traceReduced, 'fro') / norm(traceDirect, 'fro');
    fprintf('Paired interface trace, relative L2 %.5g\n', traceError);
    save('plate_comparison.mat', 'traceAxis', 'traceDirect', 'traceReduced', 'traceError', ...
         'spacing', 'rwg', 'coeffError', 'Jtrue', 'Japprox', 'relative', 'squaredPercent', 'X', 'Y');
end
