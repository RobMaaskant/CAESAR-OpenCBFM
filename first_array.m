function [Z, folder] = first_array(sites, plots)
    % FIRST_ARRAY Solve a dual-polarized line and inspect its port impedances.
    %   [Z, folder] = first_array(7) compares 14 ports with direct MoM.
    %   [Z, folder] = first_array(11) solves the 22-port extension.
    %   Pass false as the second argument to suppress the summary figure.
    if nargin < 1
        sites = 7;
    end
    if nargin < 2
        plots = true;
    end
    validateattributes(sites, {'numeric'}, {'real', 'scalar', 'integer'});
    assert(ismember(sites, [7 11]), 'Select 7 or 11 sites.');
    root = fileparts(mfilename('fullpath'));

    % The project defines 150 MHz, 0.8 m spacing and two feeds per site.
    % Only the number of sites changes between these two configurations.
    folder = run_cbfm('HBA_CBFM', false, sites);
    file = fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat');
    solved = load(file, 'Zant', 'Const');
    Z = solved.Zant;
    assert(isequal(size(Z), [2 * sites, 2 * sites]) && all(isfinite(Z(:))));
    fprintf('%d sites, %d ports at %.3f MHz\n', sites, size(Z, 1), solved.Const.Freq / 1e6);
    fprintf('Z11 = %.4f %+.4fj ohm\n', real(Z(1, 1)), imag(Z(1, 1)));
    check_port_passivity(Z);

    % The saved direct solution is valid only for the original seven sites.
    if sites == 7
        ref = load(fullfile(root, 'validation', 'seven_reciprocal.mat'), 'Zfull');
        delta = Z - ref.Zfull;
        fprintf('Relative matrix difference %.6f %%\n', ...
                100 * norm(delta, 'fro') / norm(ref.Zfull, 'fro'));
        fprintf('Largest absolute difference %.6f ohm\n', max(abs(delta(:))));
    end
    if plots
        figure('Name', 'Dual-polarized dipole line');
        ports = 1:size(Z, 1);
        plot(ports, abs(Z(:, 1)), 'o-', 'LineWidth', 1.4);
        if sites == 7
            hold on;
            plot(ports, abs(ref.Zfull(:, 1)), 'x', 'MarkerSize', 10, 'LineWidth', 1.5);
            legend('CBFM', 'Direct MoM', 'Location', 'best');
        end
        xlabel('Port index');
        ylabel('|Z(n, 1)| (ohm)');
        title(sprintf('%d sites, first impedance column', sites));
        grid on;
    end
end
