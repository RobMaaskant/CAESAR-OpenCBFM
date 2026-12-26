function [power, port] = loop_power(folder, order, excitation)
    % Integrate the upper hemisphere for the least-radiating unit port current.
    % Only for identical, coplanar loops over an infinite PEC at 150 MHz.
    d = load(fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat'), ...
             'Geom', 'Mesh', 'Zant', 'I', 'Const');
    b = load(fullfile(folder, 'EM_Output', 'Temp', 'BlkDiagCBFsFreqNo1.mat'), ...
             'BlkDiagCBFs', 'RWGIndexListCBFs');
    [U, D] = eig((d.Zant + d.Zant') / 2, 'vector');
    [~, index] = min(real(D));
    if nargin < 3
        excitation = U(:, index);
    end
    assert(abs(norm(excitation) - 1) < 1e-8);
    voltage = d.Zant * excitation;
    port = real(excitation' * voltage) / 2;
    coeff = b.BlkDiagCBFs * (d.I.Transmit * voltage);
    J = zeros(size(coeff));
    J(b.RWGIndexListCBFs) = coeff;
    xy = d.Geom.Ports(:, 1:2);
    m = d.Mesh;
    nodes = [d.Geom.x d.Geom.y d.Geom.z];
    assert(d.Const.InfGndPlane && d.Const.Freq(1) == 150e6);
    assert(max(abs(nodes(:, 3) - .50)) < 1e-10);
    J = reshape(J, 56, size(xy, 1));
    assert(norm(J(2, :).' * m.l(2) - excitation) < 1e-8);
    k = pi;
    eta = 120 * pi;

    % Tensor Gauss rule on a Duffy map of each triangle, independent of the EFIE kernel.
    [u, w] = unitGauss(6);
    [a, t] = ndgrid(u);
    weights = (w * w.') .* (1 - a);
    bary = [a(:), (1 - a(:)) .* t(:), (1 - a(:)) .* (1 - t(:))];
    pos = zeros(72 * 56, 2);
    fx = sparse(72 * 56, 56);
    fy = fx;
    for j = 1:56
        for side = 1:2
            row = (j - 1) * 72 + (side - 1) * 36 + (1:36);
            tri = m.tri(m.RWG(j, 4 + side), :);
            r = bary * nodes(tri, 1:2);
            pos(row, :) = r - xy(1, :);
            rho = r - nodes(m.RWG(j, 2 * side - 1), 1:2);
            f = (-1)^(side - 1) * m.l(j) * weights(:) .* rho;
            fx(row, j) = f(:, 1);
            fy(row, j) = f(:, 2);
        end
    end

    [z, w] = unitGauss(order);
    phi = (0:4 * order - 1).' * pi / (2 * order);
    power = 0;
    for j = 1:order
        dir = sqrt(1 - z(j)^2) * [cos(phi), sin(phi)];
        phase = exp(1i * k * (dir * pos.'));
        currents = exp(1i * k * (dir * xy.')) * J.';
        F = [sum((phase * fx) .* currents, 2), sum((phase * fy) .* currents, 2)];
        % Horizontal PEC image has opposite current. Retain the transverse field.
        F = F * (2i * sin(k * .50 * z(j)));
        intensity = abs(F(:, 1) * z(j)).^2 + abs(F(:, 2) * z(j)).^2 + ...
                    abs(F(:, 1) .* dir(:, 2) - F(:, 2) .* dir(:, 1)).^2;
        power = power + w(j) * 2 * pi * mean(intensity);
    end
    power = power * k^2 * eta / (32 * pi^2);
    fprintf('Angular order %d, integrated %.12g W, port %.12g W\n', order, power, port);
end

function [x, w] = unitGauss(n)
    j = (1:n - 1).';
    a = j ./ sqrt(4 * j.^2 - 1);
    [V, D] = eig(diag(a, 1) + diag(a, -1), 'vector');
    x = (1 + D) / 2;
    w = V(1, :).'.^2;
end
