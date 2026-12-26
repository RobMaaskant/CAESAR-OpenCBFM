function runNative(target, input, settings)
    % RUNNATIVE Launch the local MAT-file worker and propagate its exit status.
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    program = fullfile(root, 'bin', [target '_win64.exe']);
    assert(isfile(program), 'Open CompileAll.m in MATLAB and click Run first.');
    option = '';
    if nargin < 3, settings = struct(); end
    if strcmp(target, 'buildmomblock') && reciprocalQuadrature(settings)
        option = ' --reciprocal';
    end
    folder = fileparts(fileparts(pwd));
    if ispc && isfile(fullfile(folder, 'station.mat'))
        info = System.Diagnostics.ProcessStartInfo(program, [input option]);
        info.WorkingDirectory = pwd;
        info.UseShellExecute = false;
        info.CreateNoWindow = true;
        worker = System.Diagnostics.Process.Start(info);
        cleanup = onCleanup(@() releaseWorker(worker));
        while ~worker.HasExited
            stationCheckpoint('memory', folder, target, worker);
            stationCheckpoint('memory', folder, 'MATLAB');
            worker.WaitForExit(int32(10000));
        end
        status = double(worker.ExitCode);
        log = 'See memory.csv and SimOutput.log in the run folder.';
    else
        [status, log] = system(sprintf('"%s" "%s"%s', program, input, option), '-echo');
    end
    if status ~= 0
        error('CBFM:NativeFailure', '%s failed (%d) in %s\n%s', target, status, pwd, log);
    end
end

function releaseWorker(worker)
    if ~worker.HasExited
        worker.Kill();
        worker.WaitForExit();
    end
    worker.Dispose();
end
