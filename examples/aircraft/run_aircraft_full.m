function result = run_aircraft_full(folder, coarse, frequencyMHz, directionsCount, basisTolerance, referenceOnly)
    % Installed monopole on a triangulated PEC demonstrator at 30 MHz.
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    old = path;
    cleanup = onCleanup(@() path(old));
    addpath(here, fullfile(root, 'bin'), genpath(fullfile(root, 'src', 'matlab')));
    if nargin < 1 || isempty(folder), folder = tempname; end
    if nargin < 2, coarse = false; end
    if nargin < 3, frequencyMHz = 30; end
    validateattributes(frequencyMHz, {'double'}, {'real', 'finite', 'scalar', 'positive'});
    if nargin < 4, directionsCount = 0; end
    validateattributes(directionsCount, {'double'}, {'integer', 'scalar', 'nonnegative', 'finite'});
    if nargin < 5, basisTolerance = 1e-4; end
    validateattributes(basisTolerance, {'double'}, {'real', 'finite', 'scalar', 'positive', '<', 1});
    if nargin < 6, referenceOnly = false; end
    if ~isfolder(folder), mkdir(folder); end
    if coarse
        [nodes, tri, section, feed] = aircraft_mesh();
    else
        [nodes, tri, section, feed] = aircraft_refined();
    end
    g = struct('x', nodes(:, 1), 'y', nodes(:, 2), 'z', nodes(:, 3));
    mesh.tri = tri;
    mesh.rc = (nodes(tri(:, 1), :) + nodes(tri(:, 2), :) + nodes(tri(:, 3), :)) / 3;
    [mesh.A, ~] = AreaNormalTriangle(nodes(tri(:, 1), :), nodes(tri(:, 2), :), nodes(tri(:, 3), :));
    assert(min(mesh.A) > 0);
    mesh = BuildListOfRWG(struct('InfGndPlane', false), mesh, g);
    rwg = mesh.RWG;
    edges = sort([tri(:, [1 2]); tri(:, [2 3]); tri(:, [3 1])], 2);
    [~, ~, index] = unique(edges, 'rows');
    incidence = accumarray(index, 1);
    assert(max(incidence) == 3 && sum(incidence - 1) == size(rwg, 1));
    delta = mesh.rCommonEdge - feed;
    port = find(abs(delta(:, 1)) < .18 & vecnorm(delta(:, 2:3), 2, 2) < 1e-8);
    assert(numel(port) == 4 - 3 * coarse && abs(sum(mesh.l(port)) - .36) < 1e-8);
    % Positive RWG current crosses from triangle 5 to 6. Orient all strips alike.
    signFeed = sign(mesh.rc(rwg(port, 6), 3) - mesh.rc(rwg(port, 5), 3));
    weight = signFeed .* mesh.l(port);
    assert(all(signFeed));
    support = pecSupport(nodes, uint32(tri), uint32(rwg));
    n = size(rwg, 1);
    k = (2 * pi / 10) * (frequencyMHz / 30);
    entry = @(r, c) pecTile(support(r, :), support(c, :), k, 120 * pi, false, true);
    rhs = sparse(port, ones(size(port)), -weight, n, 1);
    % Assign each junction RWG once. Its two triangle supports remain intact.
    sa = section(rwg(:, 5));
    sb = section(rwg(:, 6));
    owner = min(sa, sb);
    seam = find(sa ~= sb);
    groups = max(section);
    domains = cell(groups, 1);
    lo = zeros(groups, 3);
    hi = lo;
    for b = 1:groups
        ids = find(owner == b);
        domains{b} = ids;
        pts = nodes(unique(tri(unique(rwg(ids, 5:6)), :)), :);
        lo(b, :) = min(pts);
        hi(b, :) = max(pts);
    end
    fprintf('%d triangles, %d unknowns, %d inter-section RWGs\n', size(tri, 1), n, numel(seam));

    % Store one triangle of the complex symmetric block matrix. Reuse completed
    % blocks only with the identical support table, ordering and EFIE source.
    stamp = fullfile(folder, 'model.mat');
    model = struct('k', k, 'support', support, 'owner', owner, 'source', ...
                   fileread(fullfile(root, 'src', 'buildmomblock', 'OpenMoM.c')), ...
                   'tile', fileread(fullfile(root, 'src', 'mex', 'pecTile.cpp')));
    if isfile(stamp)
        prior = load(stamp);
        assert(isequal(prior.model, model), 'Use an empty folder for a different model.');
    else
        assert(isempty(dir(fullfile(folder, '*.mat'))));
        save(stamp, 'model');
    end
    block = @(i, j) fullfile(folder, sprintf('Z_%02d_%02d.mat', i, j));
    clockStart = tic;
    for i = 1:groups
        for j = i:groups
            file = block(i, j);
            if isfile(file), continue; end
            M = entry(domains{i}, domains{j});
            assert(all(isfinite(M(:))));
            temp = fullfile(folder, 'partial.mat');
            save(temp, 'M', '-v6');
            movefile(temp, file);
            fprintf('Full MoM block %d/%d, %d/%d at %.1f s\n', i, groups, j, groups, toc(clockStart));
        end
    end
    clear M
    assembly = toc(clockStart);
    fprintf('Assembly finished in %.1f s. Starting block elimination.\n', assembly);
    % Block Gaussian elimination with pivoting within each diagonal block.
    % Keep only the upper triangle of the Schur complement in memory.
    timer = tic;
    B = cell(groups);
    factors = cell(groups, 1);
    sums = zeros(n, 1);
    f = full(rhs);
    for i = 1:groups
        for j = i:groups
            B{i, j} = readBlock(block, i, j);
            q = domains{j};
            sums(q) = sums(q) + sum(abs(B{i, j}), 1).';
            if i ~= j
                r = domains{i};
                sums(r) = sums(r) + sum(abs(B{i, j}), 2);
            end
        end
    end
    loadSeconds = toc(timer);
    timer = tic;
    for i = 1:groups
        r = domains{i};
        D = decomposition(B{i, i}, 'lu');
        factors{i} = D;
        B{i, i} = [];
        f(r) = D \ f(r);
        for j = i + 1:groups
            X = D \ B{i, j};
            q = domains{j};
            f(q) = f(q) - B{i, j}.' * f(r);
            for h = j:groups
                B{j, h} = B{j, h} - X.' * B{i, h};
            end
            B{i, j} = X;
        end
        fprintf('Eliminated section %d/%d at %.1f s\n', i, groups, toc(clockStart));
    end
    exact = f;
    for i = groups:-1:1
        r = domains{i};
        for j = i + 1:groups
            exact(r) = exact(r) - B{i, j} * exact(domains{j});
        end
    end
    fullSolve = toc(timer);
    fprintf('Full matrix load %.4f s, solve %.4f s\n', loadSeconds, fullSolve);
    % Check the factored inverse independently against the back substitution.
    check = applyInverse('notransp', rhs, B, factors, domains, n);
    assert(norm(check - exact) / norm(exact) < 1e-6);
    state = rng;
    reset = onCleanup(@() rng(state));
    rng(42);
    inverseNorm = normest1(@applyInverse, 4, [], B, factors, domains, n);
    condFull = max(sums) * inverseNorm;
    fprintf('Full EFIE estimated 1-norm condition number %.6g\n', condFull);
    clear B D X factors
    directSeconds = toc(clockStart);
    Zfull = 1 / (weight.' * exact(port));
    residual = -full(rhs);
    for i = 1:groups
        r = domains{i};
        for j = i:groups
            q = domains{j};
            M = readBlock(block, i, j);
            residual(r) = residual(r) + M * exact(q);
            if j ~= i, residual(q) = residual(q) + M.' * exact(r); end
        end
    end
    residual = norm(residual) / norm(rhs);
    fprintf('Direct MoM %.7g %+.7gj ohm, relative residual %.3g\n', real(Zfull), imag(Zfull), residual);
    assert(real(Zfull) > 0 && residual < 1e-7);
    save(fullfile(folder, 'direct.mat'), 'exact', 'Zfull', 'residual', 'directSeconds', 'condFull', 'frequencyMHz', 'loadSeconds', 'fullSolve');
    if referenceOnly
        result = struct('nodes', nodes, 'tri', tri, 'section', section, 'exact', exact, ...
                        'frequencyMHz', frequencyMHz, 'assembly', assembly, 'loadSeconds', loadSeconds, ...
                        'fullSolve', fullSolve, 'condFull', condFull, 'residual', residual, 'Zfull', Zfull);
        return
    end
    % Form the overlapping local problems from exact self and neighbour blocks.
    clockStart = tic;
    bases = cell(groups, 1);
    modes = cell(groups, 1);
    offset = 0;
    if directionsCount > 0
        training = aircraft_spectrum(nodes, tri, mesh, k, directionsCount);
    else
        angles = (0:11) * pi / 6;
        directions = [cos(angles); sin(angles); zeros(1, 12)];
        directions = [directions, [.65 * directions(1:2, :); sqrt(1 - .65^2) * ones(1, 12)]];
        centres = mesh.rCommonEdge;
        moments = (mesh.rc(rwg(:, 5), :) - nodes(rwg(:, 1), :) + ...
                   nodes(rwg(:, 3), :) - mesh.rc(rwg(:, 6), :)) .* (mesh.l / 2);
        waves = exp(1i * k * centres * directions);
        training = [waves .* moments(:, 1), waves .* moments(:, 2), waves .* moments(:, 3)];
    end
    for b = 1:groups
        r = domains{b};
        core = find(sa == b | sb == b);
        touched = unique(rwg(core, 5:6));
        halo = find(any(ismember(rwg(:, 5:6), touched), 2));
        sub = unique([core; halo]);
        [~, where] = ismember(r, sub);
        boundary = ismember(sub, seam) | ismember(sub, port);
        E = eye(numel(sub));
        T = [training(sub, :), E(:, boundary)];
        L = complex(zeros(numel(sub)));
        local = unique(owner(sub)).';
        for i = local
            rows = find(owner(sub) == i);
            [~, ri] = ismember(sub(rows), domains{i});
            for j = local(local >= i)
                cols = find(owner(sub) == j);
                [~, cj] = ismember(sub(cols), domains{j});
                M = readBlock(block, i, j);
                L(rows, cols) = M(ri, cj);
                if j ~= i, L(cols, rows) = L(rows, cols).'; end
            end
        end
        J = L \ T;
        snapshots = J(where, :);
        snapshots = snapshots ./ max(vecnorm(snapshots), eps);
        [U, S, ~] = svd([real(snapshots), imag(snapshots)], 'econ');
        rankB = nnz(diag(S) > S(1, 1) * basisTolerance);
        bases{b} = U(:, 1:rankB);
        modes{b} = offset + (1:rankB);
        offset = offset + rankB;
        fprintf('Section %d retained %d of %d modes\n', b, rankB, numel(r));
    end
    % Replay ACA on the saved matrix. Count requested entries separately.
    reduced = complex(zeros(offset));
    coupling = zeros(groups);
    source = zeros(offset, 1);
    samples = 0;
    possible = 0;
    compressed = 0;
    errorSq = 0;
    normSq = 0;
    for i = 1:groups
        source(modes{i}) = bases{i}.' * rhs(domains{i});
        for j = i:groups
            M = readBlock(block, i, j);
            gap = norm(max([lo(i, :) - hi(j, :); lo(j, :) - hi(i, :); zeros(1, 3)]));
            normSq = normSq + (1 + (i ~= j)) * norm(M, 'fro')^2;
            if gap > 4 && min(size(M)) > 20
                [approx, used] = crossBlock(@(a, b) M(a, b), 1:size(M, 1), 1:size(M, 2), 1e-5);
                samples = samples + used;
                possible = possible + numel(M);
                compressed = compressed + 1;
                errorSq = errorSq + 2 * norm(approx - M, 'fro')^2;
                M = approx;
            end
            P = bases{i}.' * M * bases{j};
            coupling(i, j) = norm(P, 'fro');
            coupling(j, i) = coupling(i, j);
            reduced(modes{i}, modes{j}) = P;
            if i ~= j, reduced(modes{j}, modes{i}) = P.'; end
        end
    end
    reducedBuild = toc(clockStart);
    condReduced = 1 / rcond(reduced);
    fprintf('Reduced estimated 1-norm condition number %.6g\n', condReduced);
    timer = tic;
    y = reduced \ source;
    reducedSolve = toc(timer);
    fprintf('Reduced build %.4f s, solve %.4f s\n', reducedBuild, reducedSolve);
    coeff = complex(zeros(n, 1));
    for i = 1:groups
        coeff(domains{i}) = bases{i} * y(modes{i});
    end
    total = toc(clockStart);
    Z = 1 / (weight.' * coeff(port));
    relative = @(a, b) norm(a - b, 'fro') / norm(b, 'fro');
    metrics = [sqrt(errorSq / normSq), relative(coeff, exact), relative(coeff(seam), exact(seam)), relative(Z, Zfull)];
    fprintf('Modes %d/%d. Input %.6f %+.6fj vs %.6f %+.6fj ohm\n', offset, n, real(Z), imag(Z), real(Zfull), imag(Zfull));
    fprintf('Relative errors, matrix %.6g, currents %.6g, interface %.6g, impedance %.6g\n', metrics);
    assert(real(Z) > 0 && real(Zfull) > 0);
    J = complex(zeros(size(tri)));
    for j = 1:n
        for side = 1:2
            t = rwg(j, 4 + side);
            rho = mesh.rc(t, :) - nodes(rwg(j, 2 * side - 1), :);
            J(t, :) = J(t, :) + (-1)^(side - 1) * mesh.l(j) * rho * coeff(j) / (2 * mesh.A(t));
        end
    end
    result = struct('nodes', nodes, 'tri', tri, 'section', section, 'feed', feed, 'Z', Z, 'Zfull', Zfull, ...
                    'metrics', metrics, 'coeff', coeff, 'exact', exact, 'seam', seam, 'modes', offset, ...
                    'samples', samples, 'possible', possible, 'compressed', compressed, 'assembly', assembly, ...
                    'frequencyMHz', frequencyMHz, 'condFull', condFull, 'condReduced', condReduced, ...
                    'residual', residual, 'total', total, 'directSeconds', directSeconds, 'J', J);
    % Retain sample local modes for inspection on the outboard wing.
    result.coupling = coupling;
    result.sectionModes = cellfun(@(x) size(x, 2), bases);
    if ~coarse
        result.wingRWG = domains{13};
        result.wingBasis = bases{13}(:, 1:min(6, size(bases{13}, 2)));
    end
    result.loadSeconds = loadSeconds;
    result.fullSolve = fullSolve;
    result.reducedBuild = reducedBuild;
    result.reducedSolve = reducedSolve;
    result.directionsCount = directionsCount;
    file = 'comparison.mat';
    if directionsCount > 0, file = sprintf('spectrum_%d.mat', directionsCount); end
    result.basisTolerance = basisTolerance;
    if basisTolerance ~= 1e-4
        file = sprintf('spectrum_%d_tol_%g.mat', directionsCount, basisTolerance);
    end
    save(fullfile(folder, file), 'result');
end

function M = readBlock(block, i, j)
    a = load(block(i, j), 'M');
    M = a.M;
end

function [M, used] = crossBlock(entry, r, s, tol)
    m = numel(r);
    n = numel(s);
    used = 0;
    U = complex(zeros(m, 0));
    V = complex(zeros(0, n));
    i = 1;
    seen = false(m, 1);
    power = 0;
    for step = 1:min(m, n)
        row = entry(r(i), s) - U(i, :) * V;
        used = used + n;
        [pivot, j] = max(abs(row));
        if pivot < 1e-15, break; end
        col = entry(r, s(j)) - U * V(:, j);
        used = used + m;
        u = col / row(j);
        power = power + (norm(u) * norm(row))^2 + 2 * real((u' * U) * (V * row'));
        U(:, end + 1) = u;
        V(end + 1, :) = row;
        seen(i) = true;
        if norm(u) * norm(row) < tol * sqrt(max(power, 0)), break; end
        col(seen) = 0;
        [~, i] = max(abs(col));
    end
    M = U * V;
end
function y = applyInverse(flag, x, B, factors, domains, n)
    % Z = U.' * D * U, with a unit block upper triangular U.
    % For complex symmetric Z, Z^(-H) x = conj(Z^(-1) conj(x)).
    switch flag
        case 'dim'
            y = n;
            return
        case 'real'
            y = false;
            return
        case 'transp'
            x = conj(x);
        case 'notransp'
            % Apply the ordinary inverse.
        otherwise
            error('Unexpected normest1 operation.');
    end
    y = full(x);
    groups = numel(domains);
    for i = 1:groups
        r = domains{i};
        for j = i + 1:groups
            q = domains{j};
            y(q, :) = y(q, :) - B{i, j}.' * y(r, :);
        end
        y(r, :) = factors{i} \ y(r, :);
    end
    for i = groups:-1:1
        r = domains{i};
        for j = i + 1:groups
            y(r, :) = y(r, :) - B{i, j} * y(domains{j}, :);
        end
    end
    if strcmp(flag, 'transp'), y = conj(y); end
end
