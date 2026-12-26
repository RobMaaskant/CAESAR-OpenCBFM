function mode = matrixStorage
    % MATRIXSTORAGE Select temporary storage independently of the numerical method.
    % The special TSA112 solver always uses its own in-memory assembly and cache.
    mode = lower(strtrim(getenv('OPENCBFM_MATRIX_STORAGE')));
    if isempty(mode)
        mode = 'auto';
    end
    assert(ismember(mode, {'auto', 'files', 'ram'}), ...
           'OPENCBFM_MATRIX_STORAGE must be auto, ram or files.');
end
