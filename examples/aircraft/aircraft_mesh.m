function [nodes, triangles, section, feed] = aircraft_mesh()
    % Approximate 737-800 without winglets. See README for drawing and assumptions.
    % Metres along +x from the nose. Shared edges join all conducting parts.
    x = [.04 .7 1.7 3 4.5 6 7.5 9 10 10.36 12 13.5 15 16.5 18 19.5 21 ...
         22.5 24 25.5 27 28.5 30 31.5 33 34.5 36 37.5 38.7 39.43];
    nodes = [];
    triangles = [];
    section = [];
    for k = 1:numel(x) - 1
        label = 1 + (k >= 11) + (k >= 18) + (k >= 23);
        for j = 0:11
            panel(body(k, j), body(k, j + 1), body(k + 1, j + 1), body(k + 1, j), label);
        end
    end
    for j = 0:11
        facet([0 0 -.6], body(1, j + 1), body(1, j), 1)
        facet([39.47 0 1.6], body(30, j), body(30, j + 1), 4)
    end
    for side = [-1 1]
        for j = 0:11
            label = 5 + 2 * (side > 0) + (j >= 6);
            for k = 11:16
                panel(wing(k, j, side), wing(k + 1, j, side), wing(k + 1, j + 1, side), wing(k, j + 1, side), label);
            end
        end
        for j = 0:4
            for k = 25:27
                panel(tail(k, j, side), tail(k + 1, j, side), tail(k + 1, j + 1, side), tail(k, j + 1, side), 9 + (side > 0));
            end
        end
        label = 12 + (side > 0);
        for j = 0:7
            for k = 0:3
                panel(engine(k, j, side), engine(k + 1, j, side), engine(k + 1, j + 1, side), engine(k, j + 1, side), label);
            end
        end
        for k = 0:1
            panel(engine(k + 2, 2, side), engine(k + 3, 2, side), wing(k + 12, 3, side), wing(k + 11, 3, side), label);
        end
    end
    for j = 0:5
        for k = 23:27
            panel(fin(k, j), fin(k + 1, j), fin(k + 1, j + 1), fin(k, j + 1), 11);
        end
    end
    front = body(9, 3);
    rear = body(10, 3);
    dz = [0 0 .30];
    for j = 0:3
        panel(front + j * dz, rear + j * dz, rear + (j + 1) * dz, front + (j + 1) * dz, 1);
    end
    feed = (front + rear) / 2 + dz;
    [nodes, ~, map] = unique(round(nodes, 10), 'rows');
    triangles = map(triangles);
    assert(size(unique(sort(triangles, 2), 'rows'), 1) == size(triangles, 1));

    function facet(p, q, r, id)
        triangles(end + 1, :) = size(nodes, 1) + (1:3);
        nodes = [nodes; p; q; r];
        section(end + 1, 1) = id;
    end

    function panel(p, q, r, s, id)
        facet(p, q, r, id)
        facet(p, r, s, id)
    end

    function p = body(i, h)
        scale = interp1([0 .7 1.7 3 4.5 6 28 31.5 36 39.47], ...
                        [0 .48 .72 .88 .97 1 1 .89 .55 0], x(i));
        z = interp1([0 4.5 28 39.47], [-.6 0 0 1.6], x(i));
        p = [x(i), 1.88 * scale * cosd(h * 30), z + 2 * scale * sind(h * 30)];
    end

    function p = wing(i, h, signY)
        root = body(i, 9 + 2 * signY);
        f = (i - 11) / 6;
        knee = [16.4 + 4.6 * f signY * 6.8 -.5];
        tip = [22.8 + 1.55 * f signY * 17.16 .85];
        if h <= 4
            p = root + (knee - root) * h / 4;
        else
            p = knee + (tip - knee) * (h - 4) / 8;
        end
    end

    function p = tail(i, h, signY)
        root = body(i, 3 - 3 * signY);
        tip = [38.25 + .4 * (i - 25) signY * 7.12 2.1];
        p = root + (tip - root) * h / 5;
    end

    function p = fin(i, h)
        root = body(i, 3);
        tip = [37.5 + .35 * (i - 23) 0 8.6];
        p = root + (tip - root) * h / 6;
    end

    function p = engine(i, h, signY)
        mount = wing(11, 3, signY);
        radius = 1 - .08 * abs(i - 1);
        p = [13.36 + i, mount(2) + radius * cosd(45 * h), -2.22 + radius * sind(45 * h)];
    end
end
