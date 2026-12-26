function [nodes, tri, section, feed] = aircraft_refined()
    % Sample continuous lofts in metres. Shared parameter lines form junctions.
    nodes = [];
    tri = [];
    section = [];
    stations = [.7 1.7 3 4.5 6 7.5 9 10 10.36 12 13.5 15 16.5 18 19.5 21 ...
                22.5 24 25.5 27 28.5 30 31.5 33 34.5 36 37.5];
    x = interp1(1:numel(stations), stations, 1:.25:numel(stations));
    [X, A] = ndgrid(x, 0:7.5:360);
    bands = 1 + sum(x(1:end - 1)' >= [3 7.5 10.36 15 19.5 24 28.5 33], 2);
    labels = repmat(bands, 1, 48);
    labels(bands == 9, [1:12 37:48]) = 10;
    patchGrid(body(X, A), labels);
    % Decrease the number of angular divisions towards each pole.
    cap([.7 .51 .33 .19 .09 .03 0], [48 48 36 30 24 12 1], 1);
    cap([37.5 37.85 38.2 38.53 38.85 39.13 39.34 39.47], [48 40 32 28 20 16 10 1], 9);
    for side = [-1 1]
        % Thin cambered lifting surfaces. Root nodes follow the shell exactly.
        [u, v] = ndgrid(0:1 / 24:1, 0:1 / 48:1);
        root = body(12 + 9 * u, 270 + 60 * side);
        knee = cat(3, 16.4 + 4.6 * u, side * 6.8 + 0 * u, -.5 + 0 * u);
        tip = cat(3, 22.8 + 1.55 * u, side * 17.16 + 0 * u, .85 + 0 * u);
        w = root + min(3 * v, 1) .* (knee - root) + max((3 * v - 1) / 2, 0) .* (tip - knee);
        w(:, :, 3) = w(:, :, 3) + .19 * sin(pi * u) .* sin(pi * v);
        patchGrid(w, 12 + 2 * (side > 0) + double(v(1:end - 1, 1:end - 1) >= .5));
        [u, v] = ndgrid(0:1 / 12:1, 0:1 / 20:1);
        root = body(33 + 4.5 * u, 90 - 90 * side);
        tip = cat(3, 38.25 + 1.2 * u, side * 7.12 + 0 * u, 2.1 + 0 * u);
        stabilizer = root + v .* (tip - root);
        stabilizer(:, :, 3) = stabilizer(:, :, 3) + .06 * sin(pi * u) .* sin(pi * v);
        patchGrid(stabilizer, 9 + (side > 0));
        % Smooth open nacelle with a pylon tied to the wing and the top rail.
        [X, A] = ndgrid(13.36:.25:17.36, 0:11.25:360);
        radius = pchip(13.36:17.36, [.92 1 .96 .85 .71], X);
        tube = cat(3, X, w(1, 13, 2) + radius .* cosd(A), -2.22 + radius .* sind(A));
        patchGrid(tube, 16 + (side > 0));
        lower = tube(9:17, 9, :);
        upper = w(1:9, 13, :);
        patchGrid(lower + linspace(0, 1, 5) .* (upper - lower), 16 + (side > 0));
    end
    [u, v] = ndgrid(0:1 / 20:1, 0:1 / 24:1);
    root = body(30 + 7.5 * u, 90);
    tip = cat(3, 37.5 + 1.75 * u, 0 * u, 8.6 + 0 * u);
    patchGrid(root + v .* (tip - root), 11);
    [X, Z] = ndgrid(linspace(10, 10.36, 5), linspace(2, 3.2, 17));
    patchGrid(cat(3, X, 0 * X, Z), 3);
    feed = [10.18 0 2.3];
    [nodes, ~, map] = unique(round(nodes, 10), 'rows');
    tri = map(tri);
    assert(size(unique(sort(tri, 2), 'rows'), 1) == size(tri, 1));
    count = accumarray(section, 1);
    fprintf('%d sections, %d triangles (%.1f mean, %d to %d per section)\n', ...
            numel(count), size(tri, 1), mean(count), min(count), max(count));

    function points = body(axial, angle)
        % Interpolate squared radius for a rounded nose and a smooth aft taper.
        r = sqrt(max(0, pchip([0 .7 1.7 3 4.5 6 28 31.5 36 38.7 39.47], ...
                              [0 .48 .72 .88 .97 1 1 .89 .55 .16 0].^2, axial)));
        centre = pchip([0 4.5 28 39.47], [-.6 0 0 1.6], axial);
        points = cat(3, axial, 1.88 * r .* cosd(angle), centre + 2 * r .* sind(angle));
    end

    function patchGrid(P, id)
        [m, n, ~] = size(P);
        ix = size(nodes, 1) + reshape(1:m * n, m, n);
        nodes = [nodes; reshape(P, [], 3)];
        a = ix(1:end - 1, 1:end - 1);
        a = a(:);
        tri = [tri; a a + m a + m + 1; a a + m + 1 a + 1];
        ids = id + zeros(m - 1, n - 1);
        section = [section; ids(:); ids(:)];
    end

    function cap(axial, counts, id)
        for row = 1:numel(counts)
            m = counts(row);
            ids = size(nodes, 1) + (1:m);
            nodes = [nodes; reshape(body(axial(row) * ones(m, 1), (0:m - 1)' * 360 / m), [], 3)];
            if row > 1
                a = 0;
                b = 0;
                n = numel(last);
                while a < n || (m > 1 && b < m)
                    p = last(mod(a, n) + 1);
                    q = ids(mod(b, m) + 1);
                    if (a + 1) * m <= (b + 1) * n
                        a = a + 1;
                        f = [p last(mod(a, n) + 1) q];
                    else
                        b = b + 1;
                        f = [p ids(mod(b, m) + 1) q];
                    end
                    if id == 1, f = fliplr(f); end
                    tri(end + 1, :) = f;
                    section(end + 1, 1) = id;
                end
            end
            last = ids;
        end
    end
end
