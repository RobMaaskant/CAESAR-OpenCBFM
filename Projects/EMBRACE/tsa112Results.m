function data = tsa112Results(folder, plots)
    % TSA112RESULTS  Loaded gap-port scattering and sheet currents at 1 GHz.
    if nargin < 2, plots = true; end
    f = fullfile(folder, 'EM_Output');
    d = load(fullfile(f, 'EngineDataFreqNo1.mat'), 'Mesh', 'Geom', 'I', 'Zant', 'Const');
    a = load(fullfile(folder, 'setup.mat'), 'audit');
    audit = a.audit;
    Z = d.Zant;
    assert(isequal(size(Z), [112, 112]) && all(isfinite(Z(:))));
    Z0 = 50; drive = 29; Id = eye(112);
    % All incident waves are zero except at the selected gap. One unit
    % incident voltage corresponds to a 2 V peak source in series with 50 ohm.
    S = (Z - Z0 * Id) / (Z + Z0 * Id);
    ip = (Z + Z0 * Id) \ (2 * Id(:, drive));
    vp = Z * ip;
    assert(norm(vp + Z0 * ip - 2 * Id(:, drive)) < 1e-8);
    assert(norm(vp - Id(:, drive) - S(:, drive)) < 1e-8);
    B = load(fullfile(f, 'Temp', 'BlkDiagCBFsFreqNo1.mat'));
    x = d.I.Transmit * vp;
    M = d.Mesh;
    g = d.Geom;
    ids = B.RWGIndexListCBFs(:);
    coeff = sparse(ids, (1:numel(ids))', 1, size(M.RWG, 1), numel(ids)) * (B.BlkDiagCBFs * x);
    ip2 = coeff(g.RWGPortIndex(:)) .* M.l(g.RWGPortIndex(:));
    portResidual = norm(ip2(:) - ip) / norm(ip);
    assert(portResidual < 1e-7, 'RWG currents do not match the loaded ports.');
    xyz = [g.x g.y g.z];
    J = complex(zeros(size(M.rc)));
    for k = 1:2
        face = M.RWG(:, 4 + k);
        vec = (-1)^(k - 1) * (M.rc(face, :) - xyz(M.RWG(:, 2 * k - 1), :));
        J = J + sparse(face, (1:numel(face))', 1, size(M.rc, 1), numel(face)) ...
            * (vec .* (M.l .* coeff ./ (2 * M.A(face))));
    end
    mag = vecnorm(J, 2, 2);
    assert(all(isfinite(mag)) && max(mag) > 0);
    data = struct('Z', Z, 'S', S, 'J', J, 'tri', M.tri, 'xyz', xyz, 'ports', g.Ports, ...
                  'drive', drive, 'Z0', Z0, 'ip', ip, 'vp', vp, 'portResidual', portResidual, ...
                  'modes', size(d.I.Transmit, 1), 'class', audit.class, 'freq', d.Const.Freq);
    data.reciprocity = norm(S - S.', 'fro') / norm(S, 'fro');
    data.maxSingular = norm(S, 2);
    data.outgoing = norm(S(:, drive))^2;
    data.covered = numel(unique(ids));
    data.relativeCurrent = 20 * log10(max(mag / max(mag), realmin));
    save(fullfile(folder, 'TSA112-results.mat'), '-struct', 'data', '-v7');
    fprintf('Modes %d, covered RWGs %d, reciprocity %.4g, largest singular value %.6g\n', ...
            data.modes, data.covered, data.reciprocity, data.maxSingular);
    fprintf('Port residual %.3g, S(29,29) %.3f dB, outgoing fraction %.6g\n', ...
            portResidual, 20 * log10(abs(S(29, 29))), data.outgoing);
    if plots
        showTSA112(data);
    end
end
