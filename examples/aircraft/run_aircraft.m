function result = run_aircraft()
    % Installed monopole on a triangulated PEC demonstrator at 30 MHz.
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    old = path;
    cleanup = onCleanup(@() path(old));
    addpath(here, fullfile(root, 'bin'), genpath(fullfile(root, 'src', 'matlab')));
    [nodes, tri, section, feed] = aircraft_mesh();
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
    port = find(vecnorm(mesh.rCommonEdge - feed, 2, 2) < 1e-8);
    assert(isscalar(port));
    support = pecSupport(nodes, uint32(tri), uint32(rwg));
    n = size(rwg, 1);
    k = 2 * pi / 10;
    entry = @(r, c) pecTile(support(r, :), support(c, :), k, 120 * pi, false, true);
    rhs = sparse(port, 1, -mesh.l(port), n, 1);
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
    clockStart = tic;
    % Near interactions are exact. Compress separated blocks by pivoted ACA.
    A = complex(zeros(n));
    samples = 0;
    possible = 0;
    compressed = 0;
    for b = 1:groups
        r = domains{b};
        for c = b:groups
            s = domains{c};
            gap = norm(max([lo(b, :) - hi(c, :); lo(c, :) - hi(b, :); zeros(1, 3)]));
            if gap > 4 && min(numel(r), numel(s)) > 20
                [M, used] = crossBlock(entry, r, s, 1e-5);
                samples = samples + used;
                possible = possible + numel(M);
                compressed = compressed + 1;
            else
                M = entry(r, s);
            end
            A(r, s) = M;
            if c ~= b, A(s, r) = M.'; end
        end
    end
    assembly = toc(clockStart);
    fprintf('ACA %d pairs, %d of %d kernel entries in far blocks\n', compressed, samples, possible);
    % Use local problems with a one-RWG collar on connected neighbours.
    % Include independent interface currents and plane-wave training fields.
    Q = sparse(n, 0);
    angles = (0:11) * pi / 6;
    directions = [cos(angles); sin(angles); zeros(1, 12)];
    directions = [directions, [.65 * directions(1:2, :); sqrt(1 - .65^2) * ones(1, 12)]];
    centres = mesh.rCommonEdge;
    moments = (mesh.rc(rwg(:, 5), :) - nodes(rwg(:, 1), :) + ...
               nodes(rwg(:, 3), :) - mesh.rc(rwg(:, 6), :)) .* (mesh.l / 2);
    waves = exp(1i * k * centres * directions);
    training = [waves .* moments(:, 1), waves .* moments(:, 2), waves .* moments(:, 3)];
    for b = 1:groups
        r = domains{b};
        core = find(sa == b | sb == b);
        touched = unique(rwg(core, 5:6));
        halo = find(any(ismember(rwg(:, 5:6), touched), 2));
        sub = unique([core; halo]);
        [~, where] = ismember(r, sub);
        boundary = ismember(sub, seam) | sub == port;
        E = eye(numel(sub));
        T = [training(sub, :), E(:, boundary)];
        J = A(sub, sub) \ T;
        snapshots = J(where, :);
        snapshots = snapshots ./ max(vecnorm(snapshots), eps);
        [U, S, ~] = svd([real(snapshots), imag(snapshots)], 'econ');
        rankB = nnz(diag(S) > S(1, 1) * 1e-4);
        Q(r, end + (1:rankB)) = U(:, 1:rankB);
    end
    coeff = Q * ((Q.' * A * Q) \ (Q.' * rhs));
    total = toc(clockStart);
    % Reference assembled independently without either reduction or ACA.
    clockStart = tic;
    direct = entry(1:n, 1:n);
    exact = direct \ full(rhs);
    directSeconds = toc(clockStart);
    Z = 1 / (mesh.l(port) * coeff(port));
    Zfull = 1 / (mesh.l(port) * exact(port));
    relative = @(a, b) norm(a - b, 'fro') / norm(b, 'fro');
    metrics = [relative(A, direct), relative(coeff, exact), relative(coeff(seam), exact(seam)), relative(Z, Zfull)];
    fprintf('Modes %d/%d. Input %.6f %+.6fj vs %.6f %+.6fj ohm\n', size(Q, 2), n, real(Z), imag(Z), real(Zfull), imag(Zfull));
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
                    'metrics', metrics, 'coeff', coeff, 'exact', exact, 'seam', seam, 'modes', size(Q, 2), ...
                    'samples', samples, 'possible', possible, 'compressed', compressed, 'assembly', assembly, ...
                    'total', total, 'directSeconds', directSeconds, 'J', J);
end

function [M, used] = crossBlock(entry, r, s, tol)
    m = numel(r);
    n = numel(s);
    used = 0;
    U = complex(zeros(m, 0));
    V = complex(zeros(0, n));
    i = 1;
    seen = false(m, 1);
    for step = 1:min(m, n)
        row = entry(r(i), s) - U(i, :) * V;
        used = used + n;
        [pivot, j] = max(abs(row));
        if pivot < 1e-15, break; end
        col = entry(r, s(j)) - U * V(:, j);
        used = used + m;
        u = col / row(j);
        U(:, end + 1) = u;
        V(end + 1, :) = row;
        seen(i) = true;
        if norm(u) * norm(row) < tol * norm(U * V, 'fro'), break; end
        col(seen) = 0;
        [~, i] = max(abs(col));
    end
    M = U * V;
end
