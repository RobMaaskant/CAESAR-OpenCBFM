function folder = TSA112(plots, meshOnly)
    % TSA112  Finite, interconnected 8-by-7 dual-polarized tapered-slot array.
    % The example builds on doctoral research at ASTRON, the Netherlands
    % Institute for Radio Astronomy. All distances are in metres.
    % Use showTSA112 to view the latest result without solving again.
    % Run TSA112(false) to suppress plots or TSA112(false,true) for mesh tests.
    if nargin < 1, plots = true; end
    if nargin < 2, meshOnly = false; end
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    oldDir = pwd; oldPath = path; oldEnv = getenv('PATH');
    restore = onCleanup(@() restoreState(oldDir, oldPath, oldEnv));
    addpath(root, genpath(fullfile(root, 'src', 'matlab')), fileparts(mfilename('fullpath')));
    addpath(fullfile(root, 'bin'));
    assert(exist('pecTile', 'file') == 3, 'Build the in-memory MEX interface with CompileAll first.');
    reset = onCleanup(@() tsa112Matrix());
    toolchain = getenv('MW_MINGW64_LOC');
    if isempty(toolchain)
        toolchain = fullfile(getenv('ProgramData'), 'MATLAB', 'SupportPackages', ...
                             ['R' version('-release')], '3P.instrset', 'mingw_w64.instrset');
    end
    setenv('PATH', [fullfile(matlabroot, 'bin', 'win64') pathsep fullfile(toolchain, 'bin') pathsep oldEnv]);
    assert(isfile(fullfile(root, 'bin', 'buildmomblock_win64.exe')), 'Run CompileAll first.');
    parent = fullfile(root, 'runs', 'EMBRACE', 'TSA112');
    if ~isfolder(parent), mkdir(parent); end
    folder = tempname(parent);
    tmp = fullfile(folder, 'EM_Output', 'Temp');
    mkdir(tmp); cd(folder);
    fprintf('Output folder %s\n', folder);
    start = tic;
    Const.ProjectPath = folder;
    Const.RamAssembly = true;
    Const.OutputDirName = 'EM_Output';
    Const.Freq = 1e9; Const.Mur = 1; Const.Epsilonr = 1;
    Const.Mu = 4 * pi * 1e-7; Const.Epsilon = 1 / (36 * pi * 1e9);
    Const.Omega = 2 * pi * Const.Freq; Const.k = Const.Omega * sqrt(Const.Mu * Const.Epsilon);
    Const.InfGndPlane = false; Const.MetalProperties = [];
    Const.RadiationEfficiency = false; Const.GaussianElimination = true;
    Const.DisplayConditionNumber = false; Const.CBFMethod = true;
    Const.FarField = false; Const.NearField = false; Const.PlotImpedances = false;
    Const.ShowCurrents = false; Const.FreqCurrentPlots = Const.Freq;
    Const.RunEngine = true; Const.RunPreProcessor = false; Const.RunPostProcessor = false;
    ExcitationField.Vin = []; ExcitationField.PW = [];
    Array.MLCBFM = false; Array.SubarrayOffsetPositions = []; Array.ScanAngle = [];
    Array.PWSDeltaPhi = 0; Array.PWSDeltaTheta = 0; Array.Polarizations = [];
    Array.RadiusGeneratingSecondaryCBFs = 0;
    CBFM.UseSymmetryImpedanceMatrix = true;
    CBFM.Threshold = 1e4; CBFM.SetTolACA = 0; CBFM.SetMinACABlockDist = 0.5;
    CBFM.ExcitationField.Vin = eye(112); CBFM.ExcitationField.PW = [];
    CBFM.PWSDeltaTheta = pi / 9; CBFM.PWSDeltaPhi = pi / 9;
    CBFM.Polarizations = [1 1]; CBFM.UserDefinedPWS = [];
    CBFM.RadiusGeneratingPrimaryCBFs = 0; CBFM.RadiusGeneratingSecondaryCBFs = 0;
    CBFM.PostTaperFunctionType = 2; CBFM.RadiusPostTaperFunction = 0; CBFM.PostTaperOffset = 0;
    CBFM.PlotTaper = false; CBFM.PlotSVSpectrum = false;
    CBFM.ShowCBFBlocks = false; CBFM.ShowCBFCurrent = false;
    [Mesh, Geom, CBFM, audit] = meshTSA112(CBFM, Const);
    CBFM = AnalyzeBlockStructureAndSymmetry(CBFM, Array, folder, 'EM_Output');
    TrianglesPerBlock = audit.owner;
    plan = fullfile(tmp, 'BlockAndPolygonData.mat');
    save(plan, 'TrianglesPerBlock', '-append');
    groups = load(plan, 'ZMoMSymmetryMatrix', 'BlockArrayPositions');
    audit.representatives = CBFM.CBFBlocks;
    audit.pairs = max(groups.ZMoMSymmetryMatrix, [], 'all');
    audit.class = zeros(112, 1);
    for id = 1:numel(CBFM.CBFBlocks)
        b = CBFM.CBFBlocks(id);
        k = find(any(CBFM.EqualBlocks == b, 2));
        if isempty(k), members = b; else, members = nonzeros(CBFM.EqualBlocks(k, :)); end
        audit.class(members) = id;
    end
    assert(all(audit.class > 0) && numel(unique(audit.class(1:56))) == 9 && numel(unique(audit.class(57:112))) == 9);
    fprintf('Mesh: %d triangles, %d RWGs. %d crosses, %d T junctions. %d supports, %d reciprocal blocks.\n', ...
            size(Mesh.tri, 1), size(Mesh.RWG, 1), audit.crosses, audit.tees, numel(audit.representatives), audit.pairs);
    save(fullfile(folder, 'EM_Output', 'MeshOfEntireStructure.mat'), 'Geom', 'Mesh', 'Array');
    save('setup.mat', 'Const', 'CBFM', 'Array', 'ExcitationField', 'audit');
    if meshOnly, return; end
    RunEMSimulator(Const, CBFM, ExcitationField, Array);
    cd(folder);
    seconds = toc(start);
    save('time.mat', 'seconds');
    tsa112Results(folder, plots);
end

function restoreState(folder, oldPath, oldEnv)
    cd(folder); path(oldPath); setenv('PATH', oldEnv);
end
