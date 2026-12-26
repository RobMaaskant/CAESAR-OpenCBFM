function err = check_buffer(root)
    % CHECK_BUFFER Exercise independent block directions with different ranks.
    %   From validation, run check_buffer(fileparts(pwd)) after CompileAll.
    if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
    tmp = tempname;
    mkdir(tmp);
    previous = pwd;
    oldPath = path;
    mode = getenv('OPENCBFM_MATRIX_STORAGE');
    env = getenv('PATH');
    cleanup = onCleanup(@() restore(tmp, previous, oldPath, mode, env));
    addpath(genpath(fullfile(root, 'src', 'matlab')));
    toolchain = getenv('MW_MINGW64_LOC');
    if isempty(toolchain)
        toolchain = fullfile(getenv('ProgramData'), 'MATLAB', 'SupportPackages', ...
                             ['R' version('-release')], '3P.instrset', 'mingw_w64.instrset');
    end
    setenv('PATH', [fullfile(matlabroot, 'bin', 'win64') pathsep ...
                    fullfile(toolchain, 'bin') pathsep env]);
    source = fullfile(fileparts(mfilename('fullpath')), 'TSA112', 'transfer', 'SimData.mat');
    a = load(source);
    % One translated image makes the reverse block independent of the forward one.
    a.ImageOffsetPositions = [0.41 0.13 0];
    a.ScanAngle = [pi / 5 pi / 4];
    a.NoOfUnitCellRWGs = uint32(size(a.RWGs, 1));
    n = size(a.Nodes, 1);
    t = size(a.Tris, 1);
    a.Nodes = [a.Nodes; a.Nodes + a.ImageOffsetPositions];
    a.Tris = [a.Tris; a.Tris + uint32(n)];
    a.RWGs = [a.RWGs; a.RWGs + uint32([n n n n t t])];
    a.Zs = [a.Zs; a.Zs];
    a.CBFMethod = true;
    a.CompressBlocks = true;
    a.UseSymmetryReducedMoMMatrix = false;
    a.NoOfUpperTriMoMBlocks = uint32(3);
    a.TotNoOfMoMBlocks = uint32(4);
    plan = makeBlockPlan([1 2; 0 3], [0 0 0; 1 0 0], [1; 2], ...
                         {eye(2), eye(3)}, {(1:2).', (5:7).'}, 1, 0, 0);
    plan.PageSize = uint32(2);
    cd(tmp);
    setenv('OPENCBFM_MATRIX_STORAGE', 'ram');
    [a.BlockPlan, buffer] = openBlockBuffer(plan, true);
    assert(~isempty(buffer));
    release = onCleanup(@() buffer.Dispose());
    save('SimData.mat', '-struct', 'a');
    runNative('buildmomblock', 'SimData.mat');
    blocks = readBlockBuffer(buffer, a.BlockPlan);
    assert(isempty(dir('Upper*.mat')) && isempty(dir('Lower*.mat')));
    assert(isempty(blocks{1, 2}) && isempty(blocks{3, 2}));
    assert(isequal(size(blocks{2, 2}), [3 2]));
    assert(norm(blocks{2, 1}.' - blocks{2, 2}, 'fro') > 1e-12);
    setenv('OPENCBFM_MATRIX_STORAGE', 'files');
    [a.BlockPlan, disabled] = openBlockBuffer(plan, true);
    assert(isempty(disabled));
    save('SimData.mat', '-struct', 'a');
    runNative('buildmomblock', 'SimData.mat');
    err = 0;
    for j = 1:2
        names = {'Upper', 'Lower'};
        for i = 1:3
            if j == 2 && i ~= 2, continue; end
            f = load(sprintf('%s%d.mat', names{j}, ceil(i / 2)));
            ref = f.Blocks{mod(i - 1, 2) + 1};
            err = max(err, norm(blocks{i, j} - ref, 'fro') / norm(ref, 'fro'));
        end
    end
    assert(err < 1e-12);
    fprintf('Two-pass buffer comparison passed, maximum relative error %.4g\n', err);
end

function restore(tmp, previous, oldPath, mode, env)
    cd(previous);
    path(oldPath);
    setenv('OPENCBFM_MATRIX_STORAGE', mode);
    setenv('PATH', env);
    rmdir(tmp, 's');
end
