function result = validate_full_mom(folder)
    % VALIDATE_FULL_MOM Solve the HBA or multilevel EMBRACE mesh directly.
    %   h = validate_full_mom(run_cbfm('HBA_CBFM', false, 7));
    %   e = validate_full_mom(run_cbfm('MLCBFM', false));
    %   The second case needs several GB of free RAM. Both require CompileAll.
    %   These PEC checks omit ACA and basis reduction.

    root = fileparts(mfilename('fullpath'));
    previous = pwd;
    oldPath = path;
    oldEnv = getenv('PATH');
    cleanup = onCleanup(@() restoreSession(previous, oldPath, oldEnv));
    addpath(root, genpath(fullfile(root, 'src', 'matlab')));
    if isfolder(fullfile(root, 'bin')), addpath(fullfile(root, 'bin')); end
    toolchain = getenv('MW_MINGW64_LOC');
    if isempty(toolchain)
        toolchain = fullfile(getenv('ProgramData'), 'MATLAB', 'SupportPackages', ...
                             ['R' version('-release')], '3P.instrset', 'mingw_w64.instrset');
    end
    setenv('PATH', [fullfile(matlabroot, 'bin', 'win64') pathsep ...
                    fullfile(toolchain, 'bin') pathsep oldEnv]);

    source = fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat');
    d = load(source, 'Const', 'Geom', 'Mesh', 'Zant');
    g = d.Geom;
    mesh = d.Mesh;
    count = size(mesh.RWG, 1);
    switch count
        case {3570, 5610}
            sites = count / 510;
            axisId = 1;
            feeds = 2;
        case 13993
            sites = 7;
            axisId = 2;
            feeds = 3;
        otherwise
            error('Use an unmodified HBA_CBFM or MLCBFM run.');
    end

    % Check the signed site spacing and local RWG orientation before reuse.
    width = count / sites;
    edges = @(site) (site - 1) * width + (1:width);
    ports = double(g.RWGPortIndex(:));
    positions = g.Ports(1:feeds:end, :);
    [locations, order] = sort(positions(:, axisId));
    ranks = zeros(sites, 1);
    ranks(order) = 1:sites;
    assert(max(abs(diff(locations, 2))) < 1e-10);
    vertices = [g.x g.y g.z];
    for site = 1:sites
        offset = positions(site, :) - positions(1, :);
        assert(max(abs(offset(setdiff(1:3, axisId)))) < 1e-10);
        local = mesh.RWG(edges(site), 1:4);
        first = mesh.RWG(edges(1), 1:4);
        delta = vertices(local(:), :) - vertices(first(:), :);
        assert(max(abs(delta - offset), [], 'all') < 1e-10, ...
               'Use MLCBFM for the seven-tile mesh with contiguous tile numbering.');
    end

    % Use isolated scratch space for the optional file worker without modifying the run directory.
    config = d.Const;
    config.ProjectPath = tempname;
    config.OutputDirName = 'EM_Output';
    config.RadiationEfficiency = false;
    mkdir(fullfile(config.ProjectPath, 'EM_Output', 'Temp'));
    mesh.Zs = zeros(size(mesh.tri, 1), 1);
    matrix = complex(zeros(count));
    central = complex(zeros(width));
    for shift = 1 - sites:sites - 1
        [rows, cols] = find(ranks.' - ranks == shift);
        block = BuildImpedanceMatrixBlock(config, g, mesh, edges(cols(1)).', ...
                                          edges(rows(1)).', 1, [], zeros(0, 3), 0);
        for k = 1:numel(rows)
            matrix(edges(rows(k)), edges(cols(k))) = block;
            if rows(k) == 1
                central = central + block;
            end
        end
    end
    cd(previous);
    rmdir(config.ProjectPath, 's');

    lengths = reshape(mesh.l(ports), [], 1);
    if feeds == 3
        % At broadside all repeated tiles carry identical RWG coefficients.
        result.Zrepeated = solvePorts(central, ports(1:3), lengths(1:3));
    elseif sites == 11
        % Extract the seven central sites before the full matrix is factored.
        selected = find(abs(ranks - ranks(1)) <= 3);
        keep = repelem(ismember((1:sites).', selected), width);
        index = cumsum(keep);
        active = keep(ports);
        result.Zseven = solvePorts(matrix(keep, keep), index(ports(active)), lengths(active));
    end
    result.Zfull = solvePorts(matrix, ports, lengths);
    if sites == 7 && feeds == 2
        result.Zseven = result.Zfull;
    end
    result.error = norm(d.Zant - result.Zfull, 'fro') / norm(result.Zfull, 'fro');
    fprintf('Relative impedance error %.4f%%\n', 100 * result.error);
end

function Z = solvePorts(matrix, ports, lengths)
    n = numel(ports);
    voltage = sparse(ports, (1:n).', -lengths, size(matrix, 1), n);
    currents = matrix \ full(voltage);
    Z = (lengths .* currents(ports, :)) \ eye(n);
end

function restoreSession(previous, oldPath, oldEnv)
    cd(previous);
    path(oldPath);
    setenv('PATH', oldEnv);
end
