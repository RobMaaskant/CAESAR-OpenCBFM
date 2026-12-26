function Display(Const, message)
    % DISPLAY Append a timestamped message without changing the working folder.
    file = fullfile(Const.ProjectPath, Const.OutputDirName, 'SimOutput.log');
    [fid, reason] = fopen(file, 'a');
    if fid < 0
        error('CBFM:LogFile', 'Cannot open %s. %s', file, reason);
    end
    closer = onCleanup(@() fclose(fid));
    fprintf(fid, '%s  %s\n', string(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), message);
    disp(message);
end
