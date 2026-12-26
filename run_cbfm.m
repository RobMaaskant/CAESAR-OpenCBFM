function folder = run_cbfm(name, plots, elementCount, resume)
    % RUN_CBFM Run a project. LOFAR resumes its latest compatible unfinished run.
    %   Set the fourth argument to false to start a new station run.
    %   run_cbfm('SquarePlate', true) displays the two current solutions.
    %   run_cbfm('HBA_CBFM', true) runs the dual-polarized line array.
    %   run_cbfm('HBA_CBFM', false, 7) solves the central seven sites.
    %   Pass an N-by-2 matrix in metres instead of a site count for a planar layout.
    %   EMBRACE cases are CBFMethod, MLCBFM, PerturbedInfArray and TSA112.
    %   run_cbfm('HBA48Tiles', false) models the station with a finite screen.
    %   run_cbfm('TSA112') displays the current and gap-port maps by default.
    if nargin < 2
        plots = any(strcmpi(name, {'TSA112', 'slots'}));
    end
    if nargin < 4
        resume = true;
    end
    if nargin < 3
        elementCount = [];
    end

    % Resolve the project folder before selecting either EM_Main function.
    projects = {'SquarePlate', 'HBA_CBFM', 'EMBRACE', 'EMBRACE', 'EMBRACE', 'LOFAR', 'EMBRACE'};
    entries = {'EM_Main', 'EM_Main', 'CBFMethod', 'MLCBFM', 'PerturbedInfArray', 'HBA48Tiles', 'TSA112'};
    labels = {'SquarePlate', 'HBA_CBFM', 'CBFMethod', 'MLCBFM', 'PerturbedInfArray', 'HBA48Tiles', 'TSA112'};
    aliases = {'plate', 'hba', 'embrace', 'multilevel', 'perturbed', 'lofar', 'slots'};
    index = find(strcmpi(name, labels) | strcmpi(name, aliases), 1);
    assert(~isempty(index), 'Choose one of these projects: %s', strjoin(labels, ', '));
    if index == 1 && ~isempty(elementCount)
        assert(isscalar(elementCount) && ismember(elementCount, [1 2]), 'Use plate refinement 1 or 2.');
    elseif ~isempty(elementCount)
        assert(index == 2, 'The element count applies only to HBA_CBFM.');
        if isstruct(elementCount)
            aperture_geometry(elementCount.kind, elementCount.radius);
        elseif isscalar(elementCount)
            validateattributes(elementCount, {'numeric'}, {'real', 'finite'});
            assert(ismember(elementCount, [7 11]), 'Choose 7 or 11 HBA elements.');
        else
            validateattributes(elementCount, {'double'}, {'real', 'finite', '2d', 'ncols', 2});
            assert(size(elementCount, 1) >= 2, 'Provide at least two [x y] rows in metres.');
            % Each aligned crossed dipole spans 0.732 m along both axes.
            for k = 2:size(elementCount, 1)
                gap = abs(elementCount(1:k - 1, :) - elementCount(k, :));
                assert(all(max(gap, [], 2) > 0.732), 'Allow clearance between the element bounding boxes.');
            end
        end
    end

    root = fileparts(mfilename('fullpath'));
    previous = pwd;
    oldPath = path;
    oldEnv = getenv('PATH');
    cleanup = onCleanup(@() restoreSession(previous, oldPath, oldEnv));
    addpath(root, genpath(fullfile(root, 'src', 'matlab')));
    if isfolder(fullfile(root, 'bin')), addpath(fullfile(root, 'bin')); end
    project = fullfile(root, 'Projects', projects{index});
    addpath(project, '-begin');
    if index == 7
        % TSA112 creates and returns its own isolated run directory.
        cd(project);
        folder = TSA112(plots);
        return
    end
    toolchain = getenv('MW_MINGW64_LOC');
    if isempty(toolchain)
        toolchain = fullfile(getenv('ProgramData'), 'MATLAB', 'SupportPackages', ...
                             ['R' version('-release')], '3P.instrset', 'mingw_w64.instrset');
    end
    setenv('PATH', [fullfile(matlabroot, 'bin', 'win64') pathsep ...
                    fullfile(toolchain, 'bin') pathsep oldEnv]);

    out = fullfile(root, 'runs', projects{index}, entries{index});
    if ~isfolder(out)
        mkdir(out);
    end
    folder = '';
    if index == 6 && resume
        signature = stationCheckpoint('signature', root);
        folder = stationCheckpoint('find', out, signature);
    end
    if isempty(folder)
        folder = tempname(out);
        mkdir(folder);
        mkdir(fullfile(folder, 'EM_Output', 'Temp'));
    end
    if index == 6
        lock = System.IO.File.Open(fullfile(folder, 'station.lock'), ...
                                   System.IO.FileMode.OpenOrCreate, System.IO.FileAccess.ReadWrite, System.IO.FileShare.None);
        releaseLock = onCleanup(@() lock.Close());
    end
    fprintf('Output folder %s\n', folder);
    cd(folder);
    entry = entries{index};
    assert(strcmpi(which(entry), fullfile(project, [entry '.m'])), ...
           'Unexpected project file. Check the MATLAB path for duplicate projects.');
    if isempty(elementCount)
        feval(entry, plots);
    else
        feval(entry, plots, elementCount);
    end
end

function restoreSession(previous, oldPath, oldEnv)
    cd(previous);
    path(oldPath);
    setenv('PATH', oldEnv);
end
