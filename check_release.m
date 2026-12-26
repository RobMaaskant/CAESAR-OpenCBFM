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
    % Check the worked designs without compiling the native kernels.
    for design = {'grid', 'ring'}
        data = load(fullfile(root, 'examples', design{1}, 'data.mat'));
        expected = 6 + 3 * strcmp(design{1}, 'grid');
        assert(isequal(size(data.xy), [expected, 2]));
        assert(isequal(size(data.Z), [2 2] * expected));
        assert(isequal(size(data.Zfull), size(data.Z)));
        difference = norm(data.Z - data.Zfull, 'fro') / norm(data.Zfull, 'fro');
        assert(difference < 2e-5);
        fprintf('%s relative impedance difference %.6g %%\n', design{1}, 100 * difference);
    end
    % Recompute the small-array errors and check the full port spaces.
    for design = {'loops', 'directors'}
        data = load(fullfile(root, 'examples', design{1}, 'data.mat'));
        expected = 253 + 36 * strcmp(design{1}, 'loops');
        assert(isequal(size(data.Z), [expected expected]));
        difference = norm(data.smallZ - data.directZ, 'fro') / norm(data.directZ, 'fro');
        assert(difference < 1e-3);
        fprintf('%s small-array relative impedance difference %.6g %%\n', design{1}, 100 * difference);
        physical = check_port_passivity(data.Z);
        assert(physical.passive && physical.reciprocity < 1e-4);
    end
    test_cbfm;
    cd(fullfile(root, 'validation'));
    check_validation;
    check_dense_loops;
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
    reference = load(fullfile(root, 'validation', 'seven_reciprocal.mat'), 'Z');
    assert(isequal(size(solution.Zant), [14 14]));
    delta = norm(solution.Zant - reference.Z, 'fro') / norm(reference.Z, 'fro');
    fprintf('Seven-site relative impedance difference from archive %.12g\n', delta);
    assert(delta < 1e-7, 'Seven-site regression threshold exceeded.');
end

function restore(original, oldPath)
    cd(original);
    path(oldPath);
end
