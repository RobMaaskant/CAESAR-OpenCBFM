function check_dense_loops(folder)
    % CHECK_DENSE_LOOPS Test the 0.80 m lattice, including its weak modes.
    % No argument checks the saved matrices. A fresh folder also tests fields.
    here = fileparts(mfilename('fullpath'));
    d = load(fullfile(here, 'dense_loops.mat'));
    Z = d.Z;
    if nargin > 0
        data = load(fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat'), 'Zant', 'Geom', 'Const');
        assert(data.Const.ReciprocalQuadrature && data.Const.Freq(1) == 150e6);
        [x, y] = meshgrid(-8:8);
        assert(max(abs(data.Geom.Ports(:, 1:2) - .8 * [x(:) y(:)]), [], 'all') < 1e-10);
        Z = data.Zant;
    end
    for A = {Z, d.Zfull}
        M = A{1};
        assert(isequal(size(M), [289 289]));
        lambda = eig((M + M') / 2);
        tolerance = 289 * eps(max(abs(lambda)));
        assert(min(lambda) >= -tolerance);
        assert(norm(M - M.', 'fro') < 1e-10 * norm(M, 'fro'));
        fprintf('Minimum resistance eigenvalue %.9g ohm\n', min(lambda));
    end
    relative = norm(Z - d.Zfull, 'fro') / norm(d.Zfull, 'fro');
    fprintf('Dense loops vs full MoM %.6g %%, maximum %.6g ohm\n', ...
            100 * relative, max(abs(Z - d.Zfull), [], 'all'));
    assert(relative < 1e-3);
    field = d.radiated;
    if nargin > 0
        field = loop_power(folder, 48, d.excitation);
    end
    accepted = real(d.excitation' * Z * d.excitation) / 2;
    fprintf('Unit-norm current, accepted %.9g W, radiated %.9g W\n', accepted, field);
    assert(field > 0 && abs(accepted - field) < 1e-3 * field);
end
