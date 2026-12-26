function runs = benchmark_cbfm(name, repeats)
    % BENCHMARK_CBFM Time complete fresh solves for one named project.
    %   CompileAll once first. Example
    %       runs = benchmark_cbfm('HBA_CBFM', 3);
    %   Each solve gets a new directory. No saved station is resumed or removed.
    %   Elapsed time includes mesh generation, integration, solution, requested
    %   fields and result files. Compilation and interactive figures are excluded.
    if nargin < 2, repeats = 1; end
    validateattributes(repeats, {'numeric'}, {'scalar', 'integer', 'positive', 'finite'});
    name = validatestring(name, {'SquarePlate', 'HBA_CBFM', 'CBFMethod', ...
                                 'MLCBFM', 'PerturbedInfArray', 'HBA48Tiles', 'TSA112'});
    root = fileparts(mfilename('fullpath'));
    previous = path;
    restore = onCleanup(@() path(previous));
    addpath(fullfile(root, 'src', 'matlab'));
    mode = string(matrixStorage());
    if strcmp(name, 'TSA112'), mode = "TSA112 cache"; end
    n = double(repeats);
    runs = table((1:n)', repmat(string(name), n, 1), repmat(mode, n, 1), ...
                 zeros(n, 1), zeros(n, 1), strings(n, 1), ...
                 'VariableNames', {'Trial', 'Project', 'Policy', 'Seconds', 'MatrixFiles', 'Folder'});
    runs.Properties.UserData = struct('matlab', version, 'platform', computer, ...
                                      'cpu', getenv('PROCESSOR_IDENTIFIER'), 'threads', getenv('CBFM_THREADS'));
    for trial = 1:n
        timer = tic;
        folder = run_cbfm(name, false, [], false);
        runs.Seconds(trial) = toc(timer);
        runs.Folder(trial) = string(folder);
        tmp = fullfile(folder, 'EM_Output', 'Temp');
        for pattern = {'Z1.mat', 'Upper*.mat', 'Lower*.mat', 'ZMoMReduced1_*.mat', 'YMoM_Block*.mat'}
            runs.MatrixFiles(trial) = runs.MatrixFiles(trial) + numel(dir(fullfile(tmp, pattern{1})));
        end
        save(fullfile(folder, 'benchmark.mat'), 'runs', 'trial');
        fprintf('%s trial %d of %d, %.3f s\n', name, trial, n, runs.Seconds(trial));
    end
    fprintf('Median %.3f s, range %.3f to %.3f s\n', ...
            median(runs.Seconds), min(runs.Seconds), max(runs.Seconds));
end
