function check_release(fresh)
    % CHECK_RELEASE Check saved data, or also build and solve a seven-site array.
    % From the repository root, run check_release or check_release(true).
    if nargin == 0
        fresh = false;
    end
    root = fileparts(mfilename('fullpath'));
    original = pwd;
    oldPath = path;
    cleanup = onCleanup(@() restore(original, oldPath));
    cd(root);
    test_cbfm;
    cd(fullfile(root, 'validation'));
    check_validation;
    if ~fresh
        return
    end

    cd(root);
    CompileAll;
    cd(fullfile(root, 'validation'));
    check_buffer(root);
    addpath(fullfile(pwd, 'TSA112', 'transfer'));
    checkTransfer(root);
    cd(root);
    folder = run_cbfm('HBA_CBFM', false, 7);
    check_port_passivity(folder);
    solution = load(fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat'), 'Zant');
    reference = load(fullfile(root, 'validation', 'seven_Z.mat'), 'Z');
    assert(isequal(size(solution.Zant), [14 14]));
    delta = norm(solution.Zant - reference.Z, 'fro') / norm(reference.Z, 'fro');
    fprintf('Seven-site relative impedance difference from archive %.12g\n', delta);
    assert(delta < 1e-7, 'Seven-site regression threshold exceeded.');
end

function restore(original, oldPath)
    cd(original);
    path(oldPath);
end
