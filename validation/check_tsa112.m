function result = check_tsa112(plots)
    % CHECK_TSA112 Verify the saved voltage-gap solution and optionally display it.
    if nargin < 1, plots = true; end
    folder = fullfile(fileparts(mfilename('fullpath')), 'TSA112');
    d = load(fullfile(folder, 'TSA112-results.mat'));
    a = jsondecode(fileread(fullfile(folder, 'TSA112-Checks.json')));
    assert(d.freq == 1e9 && d.drive == 29 && d.Z0 == 50);
    assert(d.covered == a.rwgs && d.modes == a.modes && numel(unique(d.class)) == 18);
    assert(isequal(size(d.J), [53536 3]) && all(isfinite(d.J), 'all'));
    assert(isequal(size(d.Z), [112 112]) && all(isfinite(d.Z), 'all'));
    I = eye(112);
    S = (d.Z + d.Z0 * I) \ (d.Z - d.Z0 * I);
    assert(norm(S - d.S, 'fro') < 1e-10);
    ip = (d.Z + d.Z0 * I) \ (2 * I(:, d.drive));
    vp = I(:, d.drive) + S(:, d.drive);
    assert(norm(ip - d.ip) < 1e-10 && norm(vp - d.vp) < 1e-10);
    result.reflection_dB = 20 * log10(abs(S(29, 29)));
    result.reciprocity = norm(S - S.', 'fro') / norm(S, 'fro');
    result.maxSingular = norm(S, 2);
    result.net_W = 0.5 * real(ip' * vp);
    result.radiated_W = a.radiation_30_W;
    result.powerError = abs(result.net_W - result.radiated_W) / result.net_W;
    result.peak_Apm = max(vecnorm(d.J, 2, 2));
    assert(result.reciprocity < 1e-5 && result.maxSingular <= 1 + 1e-6);
    assert(abs(result.net_W - a.accepted_W) < 1e-10 && result.powerError < 1e-4);
    assert(abs(result.reflection_dB + 5.997527913) < 1e-6);
    assert(abs(result.peak_Apm - 10.605303359) < 1e-6);
    fprintf('TSA112 reflection at gap 29  %.3f dB\n', result.reflection_dB);
    fprintf('TSA112 net gap power         %.6f mW\n', 1000 * result.net_W);
    fprintf('Recorded radiation check     %.5f %% difference\n', 100 * result.powerError);
    if plots
        oldPath = path;
        restore = onCleanup(@() path(oldPath));
        addpath(folder);
        showTSA112(d);
    end
end
