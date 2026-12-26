function PlotVoltageGainPatterns(FieldV, Const, FreqCount)
    % PLOTVOLTAGEGAINPATTERNS Show both principal cuts and the angular maps.
    % Select one excitation in the menu to inspect its complete polar map.

    frequency = Const.Freq(FreqCount) / 1e6;
    theta = FieldV.THETA(:, 1) * 180 / pi;
    phi = FieldV.PHI(1, :) * 180 / pi;
    count = size(FieldV.E, 4);
    field = sqrt(sum(abs(FieldV.E).^2, 3));
    gain = reshape(field, numel(theta), numel(phi), count);
    gain = gain ./ reshape(FieldV.GainNormFactor, 1, 1, count);
    gain = 20 * log10(max(gain, eps));
    labels = cellstr(compose('Excitation %d', (1:count).'));

    % Use sampled azimuths to avoid exact comparisons of floating-point angles.
    for angle = [0 90]
        [~, forward] = min(abs(phi - angle));
        [~, reverse] = min(abs(phi - angle - 180));
        cut = [flipud(gain(:, reverse, :)); gain(2:end, forward, :)];
        figure('Name', sprintf('Voltage patterns | %g degrees', angle));
        colororder(jet(count));
        plot([-flipud(theta); theta(2:end)], reshape(cut, [], count), 'LineWidth', 1.3);
        grid on;
        xlabel('\theta (degrees)');
        ylabel('Gain (dBi)');
        title(sprintf('Voltage gain at %g MHz, azimuth %g degrees', frequency, phi(forward)));
        legend(labels, 'Location', 'eastoutside');
    end

    figure('Name', 'Voltage pattern | Select excitation');
    ax = axes('Position', [0.12 0.12 0.72 0.72]);
    uicontrol('Style', 'popupmenu', 'String', labels, 'Units', 'normalized', ...
              'Position', [0.1 0.92 0.42 0.06], 'Callback', @(menu, ~) showMap(menu.Value));
    polarMap = @PolPlot;  % Keep the helper available after the runner restores the path.
    showMap(1);

    function showMap(index)
        axes(ax);
        cla(ax, 'reset');
        values = gain(:, :, index);
        limits = [min(values(:)) max(values(:))];
        if limits(1) == limits(2)
            limits(1) = limits(2) - 1;
        end
        polarMap(theta, phi.', values, 'color', limits);
        title(sprintf('Excitation %d at %g MHz (dBi)', index, frequency));
        colorbar;
        clim(limits);
    end
end
