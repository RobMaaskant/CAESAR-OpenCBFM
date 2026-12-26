function [fig, maps] = showTSA112(input, visible)
    % SHOWTSA112 Display the saved 112-port solution without another solve.
    % Run without arguments, or pass a run folder, result MAT file or data structure.
    if nargin < 2, visible = 'on'; end
    if nargin == 0
        here = fileparts(mfilename('fullpath'));
        input = fullfile(here, 'TSA112-results.mat');
        if ~isfile(input)
            root = fileparts(fileparts(here));
            files = dir(fullfile(root, 'runs', 'EMBRACE', 'TSA112', '*', 'TSA112-results.mat'));
            assert(~isempty(files), 'No saved TSA112 solution. Run TSA112 first or open showTSA112 in the validation folder.');
            [~, newest] = max([files.datenum]);
            input = fullfile(files(newest).folder, files(newest).name);
        end
    end
    if isstruct(input)
        d = input;
    else
        if isfolder(input), input = fullfile(input, 'TSA112-results.mat'); end
        d = load(input);
    end
    assert(isequal(size(d.S), [112, 112]) && size(d.tri, 1) == size(d.J, 1));
    magnitude = vecnorm(d.J, 2, 2);
    peak = max(magnitude);
    assert(isfinite(peak) && peak > 0 && all(isfinite(magnitude)));
    rel = 20 * log10(max(magnitude / peak, realmin));
    gap = d.ports(d.drive, :);
    x = reshape(d.xyz(d.tri(:), 1), size(d.tri));
    y = reshape(d.xyz(d.tri(:), 2), size(d.tri));
    front = min(y, [], 2) >= gap(2) - 1e-10;
    feed = max(abs(y - gap(2)), [], 2) < 0.00101 & max(abs(x - gap(1)), [], 2) < 0.063;
    assert(any(front) && any(feed));
    fprintf('Peak centroid current %.5g A/m, port %d driven at %.3g GHz\n', peak, d.drive, d.freq / 1e9);
    fprintf('Reflection %.3f dB at the %.0f ohm gap\n', 20 * log10(abs(d.S(d.drive, d.drive))), d.Z0);

    % Construct the scattering maps first so the current view opens in front.
    maps = figure('Color', 'w', 'Name', 'TSA112 | Gap-port scattering | Row 29 | 50 ohms', 'NumberTitle', 'off', ...
                  'Units', 'normalized', 'Position', [.09 .10 .78 .75], 'Visible', visible);
    grid = tiledlayout(maps, 2, 2, 'TileSpacing', 'loose', 'Padding', 'loose');
    for group = 0:1
        ids = (1:56) + 56 * group;
        v = d.S(d.drive, ids);
        xx = d.ports(ids(1:8), 1) / 0.3;
        yy = d.ports(ids(1:8:56), 2) / 0.3;
        families = {'Co-polar', 'Orthogonal'};
        for kind = 1:2
            ax = nexttile(grid);
            if kind == 1
                values = 20 * log10(max(abs(v), realmin)); limits = [-40 -10];
                colors = turbo(256); caption = 'magnitude (dB)';
            else
                values = rad2deg(angle(v)); limits = [-180 180];
                colors = hsv(256); caption = 'phase (degrees)';
            end
            imagesc(ax, xx, yy, reshape(values, 8, 7).');
            axis(ax, 'xy', 'equal', 'tight'); colormap(ax, colors); clim(ax, limits);
            colorbar(ax); hold(ax, 'on');
            title(ax, [families{group + 1} ' ' caption '  |  Row 29']);
            xlabel(ax, 'x / \lambda'); ylabel(ax, 'y / \lambda');
            if group == 0
                plot(ax, gap(1) / .3, gap(2) / .3, 'wo', 'LineWidth', 1.8, 'MarkerSize', 13);
            end
        end
    end

    fig = figure('Color', 'w', 'Name', 'TSA112 | Surface current | Port 29', 'NumberTitle', 'off', ...
                 'Units', 'normalized', 'Position', [.04 .06 .90 .82], 'Visible', visible);
    tiles = tiledlayout(fig, 2, 2, 'TileSpacing', 'loose', 'Padding', 'loose');
    palette = [19 29 116; 16 70 226; 0 157 251; 0 216 221; 55 219 127; 189 230 54; ...
               255 217 25; 255 134 25; 228 48 20; 145 0 20] / 255;
    colormap(fig, interp1(linspace(0, 1, size(palette, 1)), palette, linspace(0, 1, 256)));
    a = nexttile(tiles, [2 1]);
    drawFaces(a, d, rel, true(size(rel)), [32 61]);
    title(a, 'Full 8 \times 7 \times 2 array at 1 GHz');
    b = nexttile(tiles);
    drawFaces(b, d, rel, front, [14 25]);
    title(b, 'Cutaway at row 4  |  Port 29 exposed');
    c = nexttile(tiles);
    drawFaces(c, d, rel, feed, [148 18]);
    xlim(c, gap(1) + [-.021 .021]); ylim(c, gap(2) + [-.001 .002]);
    zlim(c, [.028 .056]); axis(c, 'vis3d');
    title(c, 'Folded edge and voltage gap at port 29');
    cb = colorbar(a, 'southoutside'); cb.Layout.Tile = 'south';
    cb.Ticks = -60:10:0;
    cb.Label.String = sprintf('Surface current (dB relative to %.3f A/m)', peak);
    drawnow;
end

function drawFaces(ax, d, rel, keep, angles)
    faces = d.tri(keep, :);
    [used, ~, lookup] = unique(faces(:));
    patch(ax, 'Vertices', d.xyz(used, :), 'Faces', reshape(lookup, size(faces)), 'FaceVertexCData', rel(keep), ...
          'FaceColor', 'flat', 'EdgeColor', 'none', 'FaceLighting', 'none');
    axis(ax, 'equal', 'tight', 'off'); view(ax, angles); clim(ax, [-60 0]);
    set(ax, 'Projection', 'orthographic', 'SortMethod', 'depth');
end
