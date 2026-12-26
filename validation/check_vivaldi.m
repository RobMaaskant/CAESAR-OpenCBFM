function results = check_vivaldi(runFolder, plots)
    % CHECK_VIVALDI Compare the seven-tile EMBRACE solution with direct MoM.
    %   check_vivaldi uses the saved MATLAB output.
    %   check_vivaldi(folder) uses a new run_cbfm('MLCBFM', false) folder.
    %   check_vivaldi(folder, false) suppresses the diagnostic figure.
    if nargin < 2, plots = true; end
    base = fileparts(mfilename('fullpath'));
    r = load(fullfile(base, 'VivaldiReference.mat'));
    if nargin < 1 || isempty(runFolder)
        a = load(fullfile(base, 'multilevel_Z.mat'));
        E = a.E;
        Z = a.Z;
        modes = a.modes;
    else
        file = fullfile(runFolder, 'EM_Output', 'EngineDataFreqNo1.mat');
        a = load(file, 'FieldV', 'Zant', 'I', 'Mesh', 'Const', 'CBFM', 'Array');
        assert(isequal(a.Const.Freq, 1e9) && a.Const.InfGndPlane);
        assert(size(a.Mesh.RWG, 1) == 13993 && a.Array.MLCBFM);
        assert(isequal(a.CBFM.ExcitationField.Vin, eye(21)));
        assert(max(abs(rad2deg(a.FieldV.THETA(1:19, 1)) - (0:5:90).')) < 1e-8);
        assert(max(abs(rad2deg(a.FieldV.PHI(1, 1:72)) - (0:5:355))) < 1e-8);
        E = a.FieldV.E(1:19, 1:72, :, :);
        Z = a.Zant;
        modes = size(a.I.Transmit, 1);
    end
    assert(modes == 532 && isequal(size(Z), [21 21]));
    assert(isequal(size(E), [19 72 3 21]));
    assert(all(isfinite(Z(:))) && all(isfinite(E(:))));
    pct = @(x, y) 100 * norm(x(:) - y(:)) / norm(y(:));
    w = sind((0:5:90).');
    w(end) = w(end) / 2;
    results.Z_pct = pct(Z, r.Zref);
    results.E_pct = pct(E, r.Eref);
    results.weighted_pct = pct(sqrt(w) .* E, sqrt(w) .* r.Eref);
    results.peak_ohm = max(abs(Z(:) - r.Zref(:)));
    results.predicted_Z_pct = pct(Z, r.Zpred);
    results.predicted_E_pct = pct(E, r.Epred);
    results.drive_pct = zeros(21, 1);
    for k = 1:21
        results.drive_pct(k) = pct(E(:, :, :, k), r.Eref(:, :, :, k));
    end
    results.angle_pct = zeros(19, 2);
    for k = 1:19
        ref = r.Eref(k, :, :, :);
        results.angle_pct(k, :) = [pct(r.E105(k, :, :, :), ref), pct(E(k, :, :, :), ref)];
    end
    fprintf('                     Z error (%%)    Field error (%%)\n');
    fprintf('105 vs full MoM      %12.5g    %12.5g\n', pct(r.Z105, r.Zref), pct(r.E105, r.Eref));
    fprintf('875 vs full MoM      %12.5g    %12.5g\n', pct(r.Z875, r.Zref), pct(r.E875, r.Eref));
    fprintf('532 vs full MoM      %12.5g    %12.5g\n', results.Z_pct, results.E_pct);
    fprintf('532 vs prediction    %12.5g    %12.5g\n', results.predicted_Z_pct, results.predicted_E_pct);
    fprintf('Weighted field error %.5g %%\n', results.weighted_pct);
    fprintf('Worst drive error    %.5g %%\n', max(results.drive_pct));
    fprintf('Peak absolute error  %.5g ohm\n', results.peak_ohm);
    if plots
        figure('Name', 'EMBRACE | Error relative to full MoM', 'Color', 'white');
        semilogy(0:5:90, results.angle_pct(:, 1), '-o', ...
                 0:5:90, results.angle_pct(:, 2), '--s', 'LineWidth', 1.4);
        grid on;
        xlabel('Angle from broadside (degrees)');
        ylabel('Relative complex field error (%)');
        legend('105 modes', '532 modes', 'Location', 'best');
    end
end
