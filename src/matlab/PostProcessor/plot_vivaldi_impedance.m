function plot_vivaldi_impedance(Z)
    % PLOT_VIVALDI_IMPEDANCE Show coupling and self impedances along seven tiles.
    %   The central tile is stored first. Within a tile, the central port
    %   precedes its neighbours at negative and positive y.
    validateattributes(Z, {'numeric'}, {'size', [21 21], 'finite'});
    centres = [0 -3 -2 -1 1 2 3] * 0.5;
    y = reshape([0; -0.125; 0.125] + centres, [], 1);
    [y, order] = sort(y);
    mutual = abs(Z(order, order));
    mutual(1:22:end) = NaN;
    layout = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax = nexttile(layout);
    imagesc(ax, mutual, 'AlphaData', isfinite(mutual));
    axis(ax, 'image');
    ax.Color = [0.93 0.94 0.95];
    ax.XTick = 2:3:20;
    ax.YTick = ax.XTick;
    ax.XTickLabel = string(order(ax.XTick));
    ax.YTickLabel = ax.XTickLabel;
    xlabel('Source port');
    ylabel('Response port');
    title('Mutual impedance in physical order');
    bar = colorbar(ax);
    bar.Label.String = '|Z_{mn}| (\Omega)';

    nexttile(layout);
    zs = diag(Z);
    plot(y, real(zs(order)), '-o', y, imag(zs(order)), '--s', 'LineWidth', 1.3);
    grid on;
    xlabel('Element position y (m)');
    ylabel('Self impedance (\Omega)');
    title('Self impedance across the array');
    legend('Resistance', 'Reactance', 'Location', 'best');
end
