function results = check_convergence
    % CHECK_CONVERGENCE Verify the fixed-mesh LOFAR study without a new solve.
    % GramZ(i,j) is the complex inner product of all entries of Zi and Zj.
    % A step uses the previous solution as its denominator.
    root = fileparts(mfilename('fullpath'));
    a = load(fullfile(root, 'diagnostics', 'convergence.mat'));
    results = readtable(fullfile(root, 'LOFAR-convergence.csv'));
    ref = load(fullfile(root, 'lofar_Z.mat'), 'Z');
    n = height(results);
    assert(n == 5 && isequal(a.threshold, [50; 100; 200; 400; 1000]));
    assert(isequal(results.threshold, a.threshold) && isequal(results.modes, a.modes));
    assert(isequal(sum(a.ranks, 1).', a.modes));
    assert(isequal(size(a.currents), [1536 n]));
    v = zeros(1536, 1);
    v(1:2:31) = 1;
    assert(isequal(v, a.voltage));
    k = find(a.threshold == 100);
    cols = (k - 1) * numel(a.ports) + (1:numel(a.ports));
    relative = @(x, y) norm(x - y, 'fro') / norm(y, 'fro');
    assert(relative(a.Zcolumns(:, cols), ref.Z(:, a.ports)) < 1e-7);
    assert(relative(a.currents(:, k), ref.Z \ v) < 1e-7);
    G = a.GramZ;
    assert(relative(G, G') < 1e-12 && min(eig((G + G') / 2)) > -1e-10 * norm(G));
    assert(abs(sqrt(real(G(k, k))) / norm(ref.Z, 'fro') - 1) < 1e-7);
    assert(a.matlabRelativeZ < 1e-7);
    p = 500 * real(a.currents' * v);
    closeEnough = @(x, y) all(abs(x - y) < 1e-7, 'all');
    assert(closeEnough(p, results.power_mW) && closeEnough(p, a.power_mW));
    assert(closeEnough(min(a.eigenvalues_ohm, [], 1).', results.min_H_ohm));
    assert(closeEnough(a.sigma50, results.max_sigma_S50));
    assert(all(results.min_H_ohm > 0) && all(results.max_sigma_S50 < 1));
    for j = 1:n
        delta = @(i) 100 * [sqrt(max(0, real(G(j, j) + G(i, i) - 2 * G(i, j)) / real(G(i, i)))), ...
                            relative(a.currents(:, j), a.currents(:, i)), abs(p(j) / p(i) - 1)];
        assert(closeEnough(delta(n), results{j, 6:8}));
        if j > 1
            assert(closeEnough(delta(j - 1), results{j, 9:11}));
        end
    end
    disp(results(:, 1:7));
    fprintf('Station reconstruction relative to MATLAB in Z = %.3e\n', a.matlabRelativeZ);
end
