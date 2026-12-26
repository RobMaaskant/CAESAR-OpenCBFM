function [pGap, pRad] = checkTSA112Power(folder)
    % CHECKTSA112POWER Compare net gap power with a full-sphere far-field integral.
    % The input is the full run folder returned by TSA112. Powers are in watts.
    r = load(fullfile(folder, 'TSA112-results.mat'));
    em = fullfile(folder, 'EM_Output');
    e = load(fullfile(em, 'EngineDataFreqNo1.mat'), 'Mesh', 'I', 'Const');
    B = load(fullfile(em, 'Temp', 'BlkDiagCBFsFreqNo1.mat'));
    pGap = 0.5 * real(r.ip' * r.vp);
    m = e.Mesh;
    values = B.BlkDiagCBFs * (e.I.Transmit * r.vp);
    ids = B.RWGIndexListCBFs(:);
    coeff = accumarray(ids, values, [size(m.RWG, 1), 1]);
    % Each RWG is affine on its support. Add the linear term to the
    % centroid value before evaluating each triangle quadrature point.
    flux = m.l .* coeff;
    slope = accumarray([m.RWG(:, 5); m.RWG(:, 6)], [flux; -flux], size(m.A)) ./ (2 * m.A);
    [b, w] = triangleRule();
    n = numel(m.A);
    xyz = zeros(7 * n, 3);
    cur = complex(zeros(7 * n, 3));
    for q = 1:7
        idx = (q - 1) * n + (1:n);
        point = b(q, 1) * m.r1 + b(q, 2) * m.r2 + b(q, 3) * m.r3;
        xyz(idx, :) = point;
        cur(idx, :) = (r.J + slope .* (point - m.rc)) .* (m.A * w(q));
    end
    k = e.Const.k;
    eta = e.Const.Omega * e.Const.Mu / k;
    pRad = zeros(1, 2);
    orders = [22 30];
    for q = 1:2
        n = orders(q);
        h = (1:n - 1) ./ sqrt(4 * (1:n - 1).^2 - 1);
        [v, d] = eig(diag(h, 1) + diag(h, -1));
        [phi, t] = ndgrid((0:2 * n - 1) * (pi / n), diag(d));
        wt = repelem(2 * v(1, :).'.^2, 2 * n) * (pi / n);
        u = [sqrt(1 - t(:).^2) .* cos(phi(:)), sqrt(1 - t(:).^2) .* sin(phi(:)), t(:)];
        integral = 0;
        for start = 1:8:size(u, 1)
            rows = start:min(start + 7, size(u, 1));
            f = exp(1i * k * (u(rows, :) * xyz.')) * cur;
            intensity = sum(abs(cross(u(rows, :), f, 2)).^2, 2);
            integral = integral + wt(rows).' * intensity;
        end
        pRad(q) = eta * k^2 * integral / (32 * pi^2);
    end
    fprintf('Net gap power %.8g W, radiated %.8g and %.8g W\n', pGap, pRad);
    fprintf('Relative power imbalance %.4g\n', abs(pGap - pRad(end)) / abs(pGap));
end

function [b, w] = triangleRule()
    b = ones(7, 3) / 3;
    a = [0.470142064105115 0.101286507323456];
    w = [0.225 repmat(0.132394152788506, 1, 3) repmat(0.125939180544827, 1, 3)];
    for j = 1:2
        for i = 1:3
            b(1 + 3 * (j - 1) + i, :) = circshift([1 - 2 * a(j) a(j) a(j)], i - 1, 2);
        end
    end
end
