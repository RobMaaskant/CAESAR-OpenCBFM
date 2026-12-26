function check_validation
    % CHECK_VALIDATION Recalculate the guide's numerical comparisons.
    root = fileparts(mfilename('fullpath'));
    p = load(fullfile(root, 'SquarePlate.mat'));
    relative = @(a, b) norm(a - b, 'fro') / norm(b, 'fro');
    cuts = relative(p.Japprox, p.Jtrue);
    fprintf('SquarePlate RWG difference    %.5f %%\n', 100 * relative(p.reducedRWG, p.fullRWG));
    fprintf('Centre cuts                  %.5f %% (squared %.5f %%)\n', 100 * cuts, 100 * cuts^2);

    names = {'hba_Z', 'seven_Z', 'MoM7', 'embrace_Z', 'multilevel_Z', 'perturbed_Z', 'lofar_Z'};
    counts = [22 14 14 21 21 3 1536];
    z = cell(size(names));
    for k = 1:numel(names)
        data = load(fullfile(root, [names{k} '.mat']), 'Z');
        assert(isequal(size(data.Z), [counts(k) counts(k)]) && all(isfinite(data.Z(:))));
        z{k} = data.Z;
        fprintf('%-16s Z11 = %.6f%+.6fi ohm\n', names{k}, real(data.Z(1)), imag(data.Z(1)));
    end
    fprintf('Seven-element MoM difference %.6f %%\n', 100 * relative(z{2}, z{3}));
    fprintf('Largest absolute difference  %.6f ohm\n', max(abs(z{2}(:) - z{3}(:))));
    expected = jsondecode(fileread(fullfile(root, 'metrics.json')));
    result = check_vivaldi([], false);
    assert(abs(result.Z_pct - expected.multilevel_Z_error_pct) < 1e-10);
    assert(abs(result.E_pct - expected.multilevel_field_error_pct) < 1e-10);
    assert(abs(result.weighted_pct - expected.multilevel_weighted_field_error_pct) < 1e-10);
    assert(result.predicted_E_pct < 1e-8 && result.predicted_Z_pct < 1e-8);
    assert(abs(100 * relative(p.reducedRWG, p.fullRWG) - expected.coeff) < 1e-8);
    assert(abs(100 * cuts - expected.cuts) < 1e-8);
    assert(abs(100 * relative(z{2}, z{3}) - expected.err) < 1e-8);

    % The same current drives corresponding ports of the seven finite tiles.
    active = sum(reshape(z{4}(1:3, :), 3, 3, 7), 3);
    fprintf('Repeated-tile difference     %.6f %%\n', 100 * relative(z{6}, active));
    buffer = load(fullfile(root, 'diagnostics', 'twoPass.mat'));
    assert(relative(z{6}, buffer.referenceZ) < 1e-10);
    assert(relative(z{6}, buffer.Z) < 1e-10);
    assert(relative(buffer.I, buffer.referenceI) < 1e-10);
    fprintf('RAM vs file transfer in Z    %.3e relative\n', relative(z{6}, buffer.referenceZ));
    v = zeros(1536, 1);
    v(1:2:31) = 1;
    i = z{7} \ v;
    assert(abs(100 * relative(z{6}, active) - expected.perr) < 1e-8);
    power_mW = 500 * real(i' * v);
    residual = norm(z{7} * i - v) / norm(v);
    assert(residual < 1e-8 && power_mW > 0);
    assert(abs(power_mW - expected.lofar_power_mW) < 1e-8);
    fprintf('Station accepted power       %.6f mW\n', power_mW);
    fprintf('Station port residual        %.3e\n', residual);
    station = check_lofar();
    assert(abs(station.eigenvalues_ohm(1) - expected.lofar_lowest_ohm(1)) < 1e-7);
    assert(abs(station.sigma50 - expected.lofar_sigma50) < 1e-8);
    for k = [1 2 3 4 5 6]
        r = check_port_passivity(z{k});
        assert(r.passive && r.sigma50 <= 1 + 1e-9);
    end
    check_tsa112(false);
    s = check_port_passivity(fullfile(root, 'TSA112', 'TSA112-results.mat'));
    assert(s.passive && s.sigma50 <= 1 + 1e-9);
    check_convergence;
    fprintf('Saved data checks passed for all seven examples.\n');
end
