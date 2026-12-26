function value = stationCheckpoint(action, folder, varargin)
    % STATIONCHECKPOINT Manage single-frequency, primary-only station runs.
    % Publish commit records only after the referenced MAT files are closed.
    value = [];
    work = fullfile(folder, 'EM_Output', 'Temp');
    mesh = fullfile(folder, 'EM_Output', 'MeshOfEntireStructure.mat');
    layout = fullfile(work, 'BlockAndPolygonData.mat');
    original = fullfile(folder, 'layout.mat');
    switch action
        case 'signature'
            files = [dir(fullfile(folder, 'Projects', 'LOFAR', '**', '*.m')); ...
                     dir(fullfile(folder, 'src', 'matlab', '**', '*.m')); ...
                     dir(fullfile(folder, 'bin', '*_win64.exe')); ...
                     dir(fullfile(folder, 'bin', ['pecTile.' mexext]))];
            value = cell(numel(files) + 1, 2);
            value(end, :) = {'reciprocalQuadrature', reciprocalQuadrature()};
            for k = 1:numel(files)
                file = fullfile(files(k).folder, files(k).name);
                value(k, :) = {file(numel(folder) + 2:end), digest(file)};
            end
        case 'find'
            value = '';
            list = dir(fullfile(folder, '*', 'station.mat'));
            [~, order] = sort([list.datenum], 'descend');
            for k = order
                candidate = list(k).folder;
                if isfile(fullfile(candidate, 'finished.mat')), continue; end
                state = load(fullfile(candidate, 'station.mat'), 'signature');
                if isequal(state.signature, varargin{1})
                    value = candidate;
                    return
                end
            end
        case 'initialize'
            copyfile(layout, original, 'f');
            state.signature = varargin{1};
            state.CBFM = varargin{2};
            state.mesh = digest(mesh);
            state.layout = digest(original);
            publish(folder, 'station.mat', state);
        case 'restore'
            state = varargin{1};
            assert(isequal(digest(mesh), state.mesh) && isequal(digest(original), state.layout), ...
                   'Station geometry checkpoint failed verification.');
            copyfile(original, layout, 'f');
        case {'commit', 'valid'}
            n = varargin{1};
            record = sprintf('primary%d.mat', n);
            file = fullfile(work, sprintf('CBFsBlock%d.mat', n));
            detail = fullfile(work, sprintf('BlockforGeneratingCBFs%d.mat', n));
            if strcmp(action, 'valid')
                value = false;
                if ~isfile(fullfile(folder, record)) || ~isfile(file) || ~isfile(detail), return; end
                try
                    state = load(fullfile(folder, record));
                    value = isequal(state.block, n) && isequal(state.basis, digest(file)) ...
                        && isequal(state.detail, digest(detail)) ...
                        && isequal(state.station, digest(fullfile(folder, 'station.mat')));
                catch err
                    warning('CBFM:Checkpoint', 'Rebuilding block %d. %s', n, err.message);
                end
                return
            end
            data = load(file);
            extra = load(detail);
            ids = data.GlobalRWGIndex(:);
            assert(isfield(extra, 'RWGTaper') && isfield(extra, 'Mesh') && isfield(extra, 'Geom'));
            assert(~isempty(data.J_CBFs) && all(isfinite(data.J_CBFs(:))) ...
                   && size(data.J_CBFs, 1) == numel(ids) && all(ids > 0 & ids == fix(ids)) ...
                   && size(data.MeshBlock.RWG, 1) == numel(ids) && isfield(data, 'GeomBlock'), ...
                   'Invalid basis or RWG mapping for block %d.', n);
            state.block = n;
            state.station = digest(fullfile(folder, 'station.mat'));
            state.basis = digest(file);
            state.detail = digest(detail);
            publish(folder, record, state);
        case 'assembly'
            % A staged native solve is usable only with identical input arrays.
            value = 'Z1.mat';
            list = dir(fullfile(folder, 'Assembly*', 'complete.mat'));
            for k = 1:numel(list)
                stage = list(k).folder;
                if isequaln(load(fullfile(stage, 'RWGsBlock1.mat')), load(fullfile(folder, 'RWGsBlock1.mat'))) ...
                        && isequaln(load(fullfile(stage, 'SimData.mat')), load(fullfile(folder, 'SimData.mat')))
                    value = fullfile(stage, 'complete.mat');
                    fprintf('Reusing native assembly from %s\n', stage);
                    return
                end
            end
        case 'memory'
            if ~ispc, return; end
            if numel(varargin) > 1
                proc = varargin{2};
            else
                proc = System.Diagnostics.Process.GetCurrentProcess();
            end
            try
                proc.Refresh();
                row = sprintf('%s,%s,%d,%d,%d,%d\n', datestr(now, 31), varargin{1}, ...
                              proc.Id, proc.WorkingSet64, proc.PeakWorkingSet64, proc.PrivateMemorySize64);
                file = fullfile(folder, 'memory.csv');
                fresh = ~isfile(file);
                fid = fopen(file, 'a');
                assert(fid >= 0, 'Cannot append memory log.');
                closeFile = onCleanup(@() fclose(fid));
                if fresh
                    fprintf(fid, 'time,stage,pid,workingBytes,peakWorkingBytes,privateBytes\n');
                end
                fprintf(fid, '%s', row);
            catch err
                if ~proc.HasExited, warning('CBFM:Memory', '%s', err.message); end
            end
        case 'complete'
            state.completed = now;
            publish(folder, 'finished.mat', state);
        otherwise
            error('Unknown station checkpoint action.');
    end
end

function publish(folder, name, state)
    temp = fullfile(folder, [name '.pending.mat']);
    save(temp, '-struct', 'state');
    movefile(temp, fullfile(folder, name), 'f');
end

function result = digest(file)
    stream = System.IO.File.OpenRead(file);
    cleanup = onCleanup(@() stream.Close());
    algorithm = System.Security.Cryptography.SHA256.Create();
    release = onCleanup(@() algorithm.Dispose());
    result = uint8(algorithm.ComputeHash(stream));
end
