function training = aircraft_spectrum(nodes, tri, mesh, k, count)
    % Integrate two transverse plane-wave tests over each RWG by a
    % seven-point degree-five triangle rule, with weights summing to one.
    q = (0:count - 1)';
    z = 1 - 2 * (q + .5) / count;
    az = q * pi * (3 - sqrt(5));
    r = sqrt(1 - z.^2);
    dirs = [r .* cos(az), r .* sin(az), z];
    pol = [-sin(az), cos(az), zeros(count, 1)];
    other = cross(dirs, pol, 2);
    assert(max(abs(sum(dirs .* other, 2))) < 1e-12);
    a = .059715871789770;
    b = .470142064105115;
    c = .797426985353087;
    d = .101286507323456;
    bary = [1 1 1] / 3;
    bary = [bary; a b b; b a b; b b a; c d d; d c d; d d c];
    weights = [.225, repmat(.132394152788506, 1, 3), repmat(.125939180544827, 1, 3)];
    rwg = mesh.RWG;
    training = complex(zeros(size(rwg, 1), 2 * count));
    for first = 1:1024:size(rwg, 1)
        ids = first:min(first + 1023, size(rwg, 1));
        for h = 1:2
            t = tri(rwg(ids, 4 + h), :);
            free = nodes(rwg(ids, 2 * h - 1), :);
            for j = 1:7
                p = bary(j, 1) * nodes(t(:, 1), :) + bary(j, 2) * nodes(t(:, 2), :) + bary(j, 3) * nodes(t(:, 3), :);
                phase = exp(1i * k * p * dirs.');
                moment = (p - free) .* ((-1)^(h - 1) * weights(j) * mesh.l(ids) / 2);
                training(ids, :) = training(ids, :) + [phase .* (moment * pol.'), phase .* (moment * other.')];
            end
        end
    end
end
