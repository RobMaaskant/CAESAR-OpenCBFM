function [basis, spectrum] = ReduceBasisFunctionSet(currents, threshold, showPlot)
    % REDUCEBASISFUNCTIONSET Retain left singular vectors above 1/threshold.
    % The calling engine handles threshold = 0 by skipping this operation.
    validateattributes(threshold, {'numeric'}, {'scalar', 'real', 'finite', '>', 1});
    validateattributes(currents, {'double'}, {'2d', 'nonempty', 'finite'});
    [U, S, ~] = svd(full(currents), 'econ');
    values = diag(S);
    if values(1) == 0
        error('CBFM:ZeroBasis', 'All snapshots vanished. Check excitation and taper.');
    end
    spectrum = values / values(1);
    basis = U(:, spectrum > 1 / threshold);
    if showPlot
        figure;
        semilogy(spectrum, 'o-');
        yline(1 / threshold, '--', 'Cutoff');
        xlabel('Mode index');
        ylabel('\sigma_n / \sigma_1');
        grid on;
    end
end
