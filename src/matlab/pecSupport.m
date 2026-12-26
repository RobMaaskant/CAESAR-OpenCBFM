function rows = pecSupport(nodes, tri, rwg)
    % PECSUPPORT Keep both ordered triangles and their respective free vertices.
    rows = zeros(size(rwg, 1), 25);
    for j = 1:2
        f = tri(rwg(:, 4 + j), :);
        v = [f rwg(:, 2 * j - 1)];
        for d = 1:4
            rows(:, 12 * (j - 1) + 3 * (d - 1) + (1:3)) = nodes(v(:, d), :);
        end
    end
    r = nodes(rwg(:, 4), :) - nodes(rwg(:, 2), :);
    rows(:, 25) = sqrt(r(:, 1).^2 + r(:, 2).^2 + r(:, 3).^2);
end
