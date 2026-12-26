function result = run_aircraft_reduced(coarse, frequencyMHz, directionsCount, basisTolerance)
    % Installed monopole on a triangulated PEC demonstrator at 30 MHz.
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    old = path;
    cleanup = onCleanup(@() path(old));
    addpath(here, fullfile(root, 'bin'), genpath(fullfile(root, 'src', 'matlab')));
    if nargin < 1, coarse = false; end
    if nargin < 2, frequencyMHz = 30; end
    validateattributes(frequencyMHz, {'double'}, {'real', 'finite', 'scalar', 'positive'});
    if nargin < 3, directionsCount = 72; end
    validateattributes(directionsCount, {'double'}, {'integer', 'scalar', 'nonnegative', 'finite'});
    if nargin < 4, basisTolerance = 1e-6; end
    validateattributes(basisTolerance, {'double'}, {'real', 'finite', 'scalar', 'positive', '<', 1});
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
    for b = 1:groups
        ids = find(owner == b);
        domains{b} = ids;
    end
    fprintf('%d triangles, %d unknowns, %d inter-section RWGs\n', size(tri, 1), n, numel(seam));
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
    % Each section uses only a local dense problem, including the neighbour collar.
    % Project self terms now and release the dense tile before the next section.
    diagonal = cell(groups, 1);
    vertices = cell(groups, 1);
    samples = 0;
    possible = 0;
    compressed = 0;
    directPairs = 0;
    localEntries = 0;
    directEntries = 0;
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
        % Thin diagonal tiles exploit transpose symmetry of the reciprocal kernel.
        for first = 1:192:numel(sub)
            slice = first:min(first + 191, numel(sub));
            earlier = 1:first - 1;
            M = entry(sub(1:slice(end)), sub(slice));
            L(1:slice(end), slice) = M;
            L(slice, earlier) = M(earlier, :).';
            localEntries = localEntries + numel(M);
        end
        J = L \ T;
        snapshots = J(where, :);
        snapshots = snapshots ./ max(vecnorm(snapshots), eps);
        [U, S, ~] = svd([real(snapshots), imag(snapshots)], 'econ');
        rankB = nnz(diag(S) > S(1, 1) * basisTolerance);
        bases{b} = U(:, 1:rankB);
        modes{b} = offset + (1:rankB);
        offset = offset + rankB;
        diagonal{b} = bases{b}.' * L(where, where) * bases{b};
        vertices{b} = unique(tri(section == b, :));
        clear L M E T J
        fprintf('Section %d retained %d of %d modes at %.1f s\n', b, rankB, numel(r), toc(clockStart));
    end
    basisTime = toc(clockStart);
    reduced = complex(zeros(offset));
    source = zeros(offset, 1);
    coupling = zeros(groups);
    ranks = zeros(groups);
    for i = 1:groups
        r = domains{i};
        reduced(modes{i}, modes{i}) = diagonal{i};
        source(modes{i}) = bases{i}.' * rhs(r);
        coupling(i, i) = norm(diagonal{i}, 'fro');
        for j = i + 1:groups
            s = domains{j};
            if ~isempty(intersect(vertices{i}, vertices{j}))
                % Directly project a sequence of thin strips of the touching block.
                P = complex(zeros(numel(modes{i}), numel(modes{j})));
                for first = 1:256:numel(s)
                    slice = first:min(first + 255, numel(s));
                    M = entry(r, s(slice));
                    P = P + (bases{i}.' * M) * bases{j}(slice, :);
                    directEntries = directEntries + numel(M);
                end
                clear M
                directPairs = directPairs + 1;
            else
                % Sample only pivot rows and columns. Never reconstruct U*V here.
                [U, V, used] = crossFactors(entry, r, s, 1e-5);
                P = (bases{i}.' * U) * (V * bases{j});
                samples = samples + used;
                possible = possible + numel(r) * numel(s);
                ranks(i, j) = size(U, 2);
                compressed = compressed + 1;
            end
            coupling(i, j) = norm(P, 'fro');
            coupling(j, i) = coupling(i, j);
            reduced(modes{i}, modes{j}) = P;
            reduced(modes{j}, modes{i}) = P.';
        end
        fprintf('Projected row %d of %d at %.1f s\n', i, groups, toc(clockStart));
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
    assert(real(Z) > 0);
    J = complex(zeros(size(tri)));
    for j = 1:n
        for side = 1:2
            t = rwg(j, 4 + side);
            rho = mesh.rc(t, :) - nodes(rwg(j, 2 * side - 1), :);
            J(t, :) = J(t, :) + (-1)^(side - 1) * mesh.l(j) * rho * coeff(j) / (2 * mesh.A(t));
        end
    end
    result = struct('nodes', nodes, 'tri', tri, 'section', section, 'feed', feed, 'Z', Z, ...
                    'coeff', coeff, 'seam', seam, 'modes', offset, 'n', n, 'J', J, ...
                    'samples', samples, 'possible', possible, 'compressed', compressed, ...
                    'directPairs', directPairs, 'directEntries', directEntries, 'ranks', ranks, ...
                    'localEntries', localEntries, 'basisTime', basisTime, 'frequencyMHz', frequencyMHz, ...
                    'condReduced', condReduced, 'total', total, 'basisTolerance', basisTolerance);
    % Retain sample local modes for inspection on the outboard wing.
    result.coupling = coupling;
    result.sectionModes = cellfun(@(x) size(x, 2), bases);
    if ~coarse
        result.wingRWG = domains{13};
        result.wingBasis = bases{13}(:, 1:min(6, size(bases{13}, 2)));
    end
    result.reducedBuild = reducedBuild;
    result.reducedSolve = reducedSolve;
    result.directionsCount = directionsCount;
end

function [U, V, used] = crossFactors(entry, r, s, tol)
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
end
