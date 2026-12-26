function [TxMax, TxMin, RxMax, RxMin] = ...
    PlotAverageSurfaceCurrent(J, Geom, Mesh, Const, Array, TxCase, TxMax, TxMin, RxCase, RxMax, RxMin, ...
                              FreqCount)
    % PLOTAVERAGESURFACECURRENT Show the current at each triangle centroid.
    % Reuse the same colour limits before and after tapering a local basis.

    frequency = Const.Freq(FreqCount);
    if ~ismember(frequency, Const.FreqCurrentPlots)
        return
    end

    vertices = [Geom.x Geom.y Geom.z];
    faces = Mesh.tri;
    faces(Mesh.GNDtriIndex, :) = [];
    offsets = [0 0 0];
    if ~Array.MLCBFM && ~isempty(Array.SubarrayOffsetPositions)
        offsets = [offsets; Array.SubarrayOffsetPositions];
    end

    if ~isempty(J.Transmit)
        [TxMax, TxMin] = drawCurrent(J.Transmit(:, :, TxCase), TxMax, TxMin, 'Transmit');
    end
    if ~isempty(J.Receive)
        [RxMax, RxMin] = drawCurrent(J.Receive(:, :, RxCase), RxMax, RxMin, 'Receive');
    end

    function [upper, lower] = drawCurrent(current, upper, lower, mode)
        magnitude = sqrt(sum(abs(current).^2, 2));
        magnitude(Mesh.GNDtriIndex) = [];
        values = 20 * log10(magnitude);
        finite = values(isfinite(values));
        if isempty(finite)
            finite = 0;
        end
        if isempty(upper)
            upper = max(finite);
        end
        if isempty(lower)
            lower = min(finite);
        end
        if lower >= upper
            lower = upper - 1;
        end
        values(~isfinite(values)) = lower;

        figure('Name', [mode ' | Surface current']);
        hold on;
        for n = 1:size(offsets, 1)
            patch('Faces', faces, 'Vertices', vertices + offsets(n, :), ...
                  'FaceVertexCData', values, 'FaceColor', 'flat');
        end
        colormap(jet(256));
        clim([lower upper]);
        colorbar;
        daspect([1 1 1]);
        if all(vertices(:, 3) == vertices(1, 3))
            view(2);
        else
            view(3);
        end
        axis tight;
        grid on;
        xlabel('x (m)');
        ylabel('y (m)');
        zlabel('z (m)');
        title(sprintf('%s current |J| (dB A/m) at %g MHz', mode, frequency / 1e6));
    end
end
