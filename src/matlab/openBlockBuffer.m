function [plan, buffer] = openBlockBuffer(plan, bothPasses)
    % OPENBLOCKBUFFER Set up a private, page-file-backed Windows section.
    % No matrix file is created. The worker writes interleaved complex doubles.
    buffer = [];
    if nargin < 2, bothPasses = false; end
    plan.BothPasses = logical(bothPasses);
    dims = blockBufferLayout(plan);
    entries = sum(prod(dims, 1));
    bytes = 16 * entries + 8;
    % Account for the shared section, conversion buffers and MATLAB copies.
    if bytes >= 2^31 || ~matrixBufferFits(5 * bytes)
        return
    end
    name = ['OpenCBFM_' char(System.Guid.NewGuid().ToString('N'))];
    try
        if System.Environment.Version.Major >= 5
            NET.addAssembly('System.IO.MemoryMappedFiles');
        else
            NET.addAssembly('System.Core');
        end
        buffer = System.IO.MemoryMappedFiles.MemoryMappedFile.CreateNew(name, int64(bytes));
    catch err
        if strcmp(matrixStorage(), 'ram')
            rethrow(err);
        end
        warning('OpenCBFM:Buffer', 'Using file transfer. %s', err.message);
        return
    end
    plan.BufferName = name;
    plan.BufferBytes = bytes;
end
