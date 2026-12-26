function result = run_aircraft_adaptive()
    clockStart = tic;
    % Installed monopole on a triangulated PEC demonstrator at 30 MHz.
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    old = path;
    cleanup = onCleanup(@() path(old));
    addpath(here, fullfile(root, 'bin'), genpath(fullfile(root, 'src', 'matlab')));
    coarse = false; frequencyMHz = 30; directionsCount = 72;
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

    % Retain only the near operator and ACA factors in RAM for residual evaluation.
    % No interactions, fields or basis vectors are read from a previous run.
    samples = 0; possible = 0; directPairs = 0;
    for i = 1:groups, verts{i} = unique(tri(section == i, :)); end
    count = 0; H = cell(groups); D = cell(groups, 1);
    for i = 1:groups
        for j = i:groups
            r = domains{i}; s = domains{j};
            if i ~= j && isempty(intersect(verts{i}, verts{j}))
                [U, V, used] = crossFactors(entry, r, s, 1e-6);
                samples = samples + used; possible = possible + numel(r) * numel(s);
                H{i, j} = {U, V}; count = count + 1;
            else
                M = entry(r, s); H{i, j} = M;
                directPairs = directPairs + (i ~= j);
            end
            if i == j, D{i} = decomposition(M, 'lu'); end
        end
        fprintf('Operator row %d/%d, %.2f s\n', i, groups, toc(clockStart))
    end

    operatorTime = toc(clockStart);
    training = aircraft_spectrum(nodes, tri, mesh, k, directionsCount);
    offset = 0; bases = cell(groups, 1); modes = bases; prim = bases;
    % Physical primary responses and secondary currents induced by neighbours.
    for b = 1:groups
        r = domains{b};
        verts{b} = unique(tri(section == b, :));
        L = H{b, b};
        T = training(r, :);
        if any(rhs(r)), T = [T, full(rhs(r))]; end
        J = L \ T;
        [U, S, ~] = svd([real(J) imag(J)], 'econ');
        prim{b} = U(:, diag(S) > S(1, 1) * 1e-6);
    end
    for b = 1:groups
        r = domains{b};
        F = [];
        for j = 1:groups
            if j == b || isempty(intersect(verts{b}, verts{j})), continue, end
            M = H{min(b, j), max(b, j)};
            if b > j, M = M.'; end
            F = [F, -M * prim{j}];
        end
        L = H{b, b};
        J = L \ F;
        J = J - prim{b} * (prim{b}.' * J);
        [U, S, ~] = svd([real(J), imag(J)], 'econ');
        Q = [prim{b}, U(:, diag(S) > S(1, 1) * 1e-5)];
        [bases{b}, ~] = qr(Q, 0);
        rankB = size(Q, 2);
        modes{b} = offset + (1:rankB);
        offset = offset + rankB;
        fprintf('Section %d: primary %d total %d\n', b, size(prim{b}, 2), rankB)
    end

    basisTime = toc(clockStart) - operatorTime;
    wingBasis = [prim{13}(:, 1:3), bases{13}(:, size(prim{13}, 2) + (1:3))];
    Q = sparse(n, 0); rows = cell(groups, 1);
    for b = 1:groups
        rows{b} = 1:numel(domains{b});
        q = sparse(n, size(bases{b}, 2)); q(domains{b}, :) = bases{b}; Q = [Q q];
    end
    A = zeros(n, size(Q, 2), 'like', 1i);
    for i = 1:groups
        r = domains{i};
        for j = i:groups
            s = domains{j}; M = H{i, j};
            if iscell(M)
                A(r, modes{j}) = M{1} * (M{2} * bases{j});
                A(s, modes{i}) = M{2}.' * (M{1}.' * bases{i}); continue
            end
            A(r, modes{j}) = M * bases{j};
            if i ~= j, A(s, modes{i}) = M.' * bases{i}; end
        end
    end
    R = full(Q.' * A);
    coupling = zeros(groups);
    for i = 1:groups
        for j = 1:groups
            coupling(i, j) = norm(R(modes{i}, modes{j}), 'fro');
        end
    end
    reducedBuild = toc(clockStart);
    fprintf('Initial build %.4f s, %d modes, %d far pairs, %d near pairs\n', reducedBuild, offset, count, directPairs)
    timer = tic;
    rootF = decomposition(R, 'lu'); F = @(b) rootF \ b;
    x = F(full(Q.' * rhs));
    coef = Q * x;
    res = full(rhs) - A * x;
    initialSolve = toc(timer);
    assert(count == 113)
    history = []; responses = [];
    for step = 0:70
        history(:, step + 1) = res; responses(:, step + 1) = coef;
        if step == 0
            alpha = 1;
        else
            weights = (history(:, 1:end - 1) - res) \ (-res);
            alpha = [weights; 1 - sum(weights)];
        end
        mixed = responses * alpha; rr = norm(history * alpha) / norm(rhs);
        fprintf('Correction %d, %d modes, residual %.8g, %.2f s\n', step, size(Q, 2), rr, toc(timer))
        if rr < 0.003 || step == 70, break, end
        W = sparse(n, 2 * groups); AW = complex(zeros(n, 2 * groups));
        for b = 1:groups
            r = domains{b};
            u = D{b} \ res(r);
            V = [real(u), imag(u)];
            for h = 1:2, V = V - bases{b} * (bases{b}.' * V); end
            [V, ~] = qr(V, 0);
            bases{b} = [bases{b}, V];
            id = 2 * b - 1:2 * b;
            W(r, id) = V;
            for i = 1:groups
                M = H{min(i, b), max(i, b)};
                if iscell(M)
                    if i < b, AW(domains{i}, id) = M{1} * (M{2} * V); else, AW(domains{i}, id) = M{2}.' * (M{1}.' * V); end
                    continue
                elseif i > b, M = M.'; end
                AW(domains{i}, id) = M * V;
            end
        end
        B = full(W.' * A).';
        E = F(B);
        delta = (full(W.' * AW) - B.' * E) \ full(W.' * res);
        x = [x - E * delta; delta];
        Q = [Q, W]; A = [A, AW];
        coef = Q * x; res = full(rhs) - A * x;
        if step == 0
            K = B; C = full(W.' * AW); G = E;
        else
            C = [C B(p + 1:end, :); B(p + 1:end, :).' full(W.' * AW)];
            K = [K B(1:p, :)]; G = [G (rootF \ B(1:p, :))];
        end
        if step == 0, p = size(R, 1); end
        S = C - K.' * G;
        F = @(b) invblock(b, p, rootF, G, K, S);
    end
    reducedSolve = toc(timer);
    Z = 1 / (weight.' * mixed(port));
    J = field(mixed, mesh, rwg, nodes, tri);
    result = struct('nodes', nodes, 'tri', tri, 'section', section, 'feed', feed, 'Z', Z, ...
                    'n', n, 'modes', size(Q, 2), 'initialModes', offset, 'steps', step, 'acaResidual', rr, ...
                    'coeff', mixed, 'seam', seam, 'J', J, 'frequencyMHz', frequencyMHz, ...
                    'coupling', coupling, 'samples', samples, 'possible', possible, 'compressed', count, ...
                    'directPairs', directPairs, 'operatorTime', operatorTime, 'basisTime', basisTime, ...
                    'reducedBuild', reducedBuild, 'initialSolve', initialSolve, 'reducedSolve', reducedSolve, ...
                    'wingBasis', wingBasis, 'wingRWG', domains{13});
    fprintf('Adaptive build %.5f s, solve including enrichment %.5f s, feed %.8g %+.8gj\n', reducedBuild, reducedSolve, real(Z), imag(Z))
end

function X = invblock(b, p, rootF, G, K, S)
    u = rootF \ b(1:p, :); v = S \ (b(p + 1:end, :) - K.' * u);
    X = [u - G * v; v];
end
function J = field(coeff, mesh, rwg, nodes, tri)
    J = complex(zeros(size(tri)));
    for j = 1:size(rwg, 1)
        for side = 1:2
            t = rwg(j, 4 + side); rho = mesh.rc(t, :) - nodes(rwg(j, 2 * side - 1), :);
            J(t, :) = J(t, :) + (-1)^(side - 1) * mesh.l(j) * rho * coeff(j) / (2 * mesh.A(t));
        end
    end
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
