function err = checkTransfer(root)
    % CHECKTRANSFER Compare the in-memory interface to the native reference.
    % Supply the root of the compiled OpenCBFM package.
    old = path;
    restore = onCleanup(@() path(old));
    addpath(fullfile(root, 'bin'), fullfile(root, 'src', 'matlab'));
    here = fileparts(mfilename('fullpath'));
    a = load(fullfile(here, 'SimData.mat'));
    b = load(fullfile(here, 'RWGsBlock1.mat'));
    c = load(fullfile(here, 'Z1.mat'));
    r = pecSupport(a.Nodes, a.Tris, a.RWGs);
    omega = 2 * pi * double(a.Freq);
    mu = 4 * pi * 1e-7 * double(a.Mur);
    k = omega * sqrt(mu * double(a.Epsr) / (36 * pi * 1e9));
    test = pecTile(r(b.ObservationRWGs, :), r(b.SourceRWGs, :), k, omega * mu / k);
    err = norm(test - c.ZBlock, 'fro') / norm(c.ZBlock, 'fro');
    fprintf('%d entries, relative error %.4g\n', numel(test), err);
    assert(err < 1e-10);
end
