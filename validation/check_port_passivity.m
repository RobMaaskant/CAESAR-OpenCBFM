function report = check_port_passivity(input)
    % CHECK_PORT_PASSIVITY Test net accepted power for all port excitations.
    %   report = check_port_passivity(Z) uses a complex impedance matrix in ohms.
    %   A MAT file with Z or Zant, or a run_cbfm folder, is also accepted.
    %   For an antenna with passive materials and consistent current directions,
    %   real(i' * Z * i) must be nonnegative for every complex port current i.
    %   Use an output to inspect a failing case. With no output a failure raises
    %   an error so a release test cannot silently pass.
    if ischar(input) || isstring(input)
        if isfolder(input)
            input = fullfile(input, 'EM_Output', 'EngineDataFreqNo1.mat');
        end
        names = who('-file', input);
        if ismember('Zant', names)
            data = load(input, 'Zant');
            Z = data.Zant;
        else
            data = load(input, 'Z');
            Z = data.Z;
        end
    else
        Z = input;
    end
    validateattributes(Z, {'double'}, {'nonempty', 'square', 'finite'});
    H = (Z + Z') / 2;
    [U, lambda] = eig(H, 'vector');
    lambda = real(lambda);
    [worst, index] = min(lambda);
    report.eigenvalues_ohm = sort(lambda);
    report.roundoff_ohm = size(Z, 1) * eps(max(1, max(abs(lambda))));
    report.negativeModes = nnz(lambda < -report.roundoff_ohm);
    report.passive = report.negativeModes == 0;
    report.reciprocity = norm(Z - Z.', 'fro') / max(norm(Z, 'fro'), realmin);
    % Specify the peak-phasor current norm, not the current per port.
    report.current_A = 1e-3 * U(:, index);
    report.voltage_V = Z * report.current_A;
    report.power_W = 0.5 * real(report.current_A' * report.voltage_V);
    R = 50 * eye(size(Z));
    report.sigma50 = norm((Z - R) / (Z + R), 2);
    fprintf('%d ports, minimum eigenvalue %.8g ohm, %d negative modes\n', ...
            size(Z, 1), worst, report.negativeModes);
    fprintf('Minimum power for 1 mA current norm %.8g uW, max singular value of S at 50 ohm %.9g\n', ...
            report.power_W * 1e6, report.sigma50);
    if ~nargout && ~report.passive
        error('OpenCBFM:Nonpassive', 'Negative accepted power for a port excitation.');
    end
end
