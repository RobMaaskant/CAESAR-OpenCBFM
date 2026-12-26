function report = check_lofar(input)
    % CHECK_LOFAR Test a new 170 MHz station solve or the archived result.
    %   With no arguments this uses the saved 1536-port impedance matrix.
    %   Supply the HBA48Tiles run folder to test a different station solution.
    base = fileparts(mfilename('fullpath'));
    if nargin == 0
        input = fullfile(base, 'lofar_Z.mat');
    end
    if isfolder(input)
        a = load(fullfile(input, 'EM_Output', 'EngineDataFreqNo1.mat'), 'Zant');
        Z = a.Zant;
    else
        a = load(input, 'Z');
        Z = a.Z;
    end
    assert(isequal(size(Z), [1536, 1536]));
    report = check_port_passivity(Z);
    assert(report.passive && report.sigma50 <= 1 + 1e-9);
    assert(report.reciprocity < 1e-5);

    % The four old unit-norm current directions span the entire negative
    % subspace of the archived complex-basis solution at this frequency.
    d = load(fullfile(base, 'diagnostics', 'legacyDirections.mat'));
    U = d.U;
    assert(norm(U' * U - eye(4), 'fro') < 1e-10);
    old = U' * d.voltage;
    assert(nnz(d.spectrum < 0) == 4);
    assert(norm((old + old') / 2 - diag(d.spectrum(1:4)), 'fro') < 1e-8);
    fixed = U' * (Z * U);
    report.legacyMinimum = min(eig((fixed + fixed') / 2));
    assert(report.legacyMinimum > 0);
    fprintf('Former negative subspace, new minimum %.9g ohm\n', report.legacyMinimum);

    % Station tiles 1, 2 and 5 retain the corresponding local bases.
    % T maps old complex modes into the real span. A3 and A6 contain
    % the same 792 pair interactions at two inverse ACA tolerances.
    p = load(fullfile(base, 'diagnostics', 'projection.mat'));
    expected = [-116.22206342, 66.23619503; -158.81860893, 67.56686573];
    sigma = [1.248193114, 0.864370111; 1.314188681, 0.876839409];
    for k = 1:2
        if k == 1, A = p.A3; else, A = p.A6; end
        for j = 1:2
            if j == 1
                B = p.T.' * A * p.T;
                V = p.T.' * p.V;
            else
                B = A;
                V = p.V;
            end
            Y = -V.' * (B \ V);
            Ztest = Y \ eye(96);
            h = min(eig((Ztest + Ztest') / 2));
            s = norm((Ztest - 50 * eye(96)) / (Ztest + 50 * eye(96)), 2);
            fprintf('Three tiles, SetTolACA %g, real basis %d, minimum %.7g ohm, max sigma %.8g\n', ...
                    10^(3 * k), j - 1, h, s);
            assert(abs(h - expected(k, j)) < 1e-5 && abs(s - sigma(k, j)) < 1e-7);
        end
    end
end
