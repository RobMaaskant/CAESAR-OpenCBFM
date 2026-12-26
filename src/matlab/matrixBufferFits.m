function ok = matrixBufferFits(bytes)
    % MATRIXBUFFERFITS Limit auxiliary buffers, not the size of the final solve.
    mode = matrixStorage();
    ok = ~strcmp(mode, 'files') && ispc && isfinite(bytes) && bytes > 0;
    if ~ok || strcmp(mode, 'ram')
        return
    end
    [~, system] = memory;
    available = min(system.PhysicalMemory.Available, system.SystemMemory.Available);
    ok = bytes <= min(1024 * 2^20, available / 4);
end
