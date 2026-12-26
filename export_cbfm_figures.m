function output = export_cbfm_figures(folders, output, cases)
    % EXPORT_CBFM_FIGURES Recreate the EM guide figures from MATLAB solutions.
    %   With no arguments this runs all seven projects, including the full LOFAR station.
    %   To reuse results, pass the seven run folders in the order listed below.
    %   Pass case indices as a third argument to export selected projects.
    %   Use [] in the folder list for any omitted project.
    %   Cases 1 to 6 need EM_Output and Temp. Case 7 uses TSA112-results.mat.

    root = fileparts(mfilename('fullpath'));
    names = {'SquarePlate', 'HBA_CBFM', 'CBFMethod', 'MLCBFM', 'PerturbedInfArray', 'HBA48Tiles', 'TSA112'};
    if nargin < 1 || isempty(folders)
        folders = cellfun(@(s) run_cbfm(s, false), names, 'UniformOutput', false);
    end
    if nargin < 2
        output = fullfile(root, 'figures');
    end
    if ~isfolder(output)
        mkdir(output);
    end
    previous = pwd;
    oldPath = path;
    restore = onCleanup(@() restoreSession(previous, oldPath));
    addpath(genpath(fullfile(root, 'src', 'matlab')));
    [ok, info] = fileattrib(output);
    assert(ok, 'Cannot open the figure directory.');
    output = info.Name;
    if isstring(folders)
        folders = cellstr(folders);
    end
    assert(iscell(folders), 'Provide run folders in a cell array or string array.');
    assert(ismember(numel(folders), [6 7]), 'Provide six or seven run folders.');

    % Select a subset to regenerate individual plots without rerunning the solver.
    if nargin < 3
        cases = 1:numel(folders);
    end
    validateattributes(cases, {'numeric'}, {'vector', 'integer', '>=', 1, '<=', numel(folders)});
    for k = cases(:).'
        cd(previous);
        [ok, info] = fileattrib(folders{k});
        assert(ok, 'Missing run folder for %s.', names{k});
        folder = info.Name;
        if k == 7
            addpath(fullfile(root, 'Projects', 'EMBRACE'));
            [current, maps] = showTSA112(folder, 'off');
            finish(current, output, 'TSA112_current');
            finish(maps, output, 'TSA112_coupling');
            continue
        end
        source = fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat');
        fprintf('Exporting %s\n', names{k});
        d = load(source, 'Const', 'Geom', 'Mesh', 'I', 'CBFM', 'Array');
        d.Const.ProjectPath = folder;
        d.Const.FreqCurrentPlots = d.Const.Freq(1);

        if k == 1
            plate = load(fullfile(folder, 'plate_reduced.mat'), 'Jvec');
            d.Const.CBFMethod = false;
            map(d, plate.Jvec, 'SquarePlate_CBFM', output, k);
            map(d, d.I.Receive(:, 1), 'SquarePlate_MoM', output, k);
            cuts = load(fullfile(folder, 'plate_comparison.mat'));
            plotCuts(cuts, output);
        else
            % Reconstruct the physical current for the first voltage drive.
            d.CBFM.ExcitationField.Vin = d.CBFM.ExcitationField.Vin(1, :);
            d.CBFM.ExcitationField.PW = [];
            d.I.Transmit = d.I.Transmit(:, 1);
            d.I.Receive = [];
            J = GetCurCentroids(d.Geom, d.Mesh, d.Const, d.I, d.CBFM, d.Array.MLCBFM, 1);
            map(d, J.Transmit(:, :, 1), names{k}, output, k);
            a = load(source, 'Zant');
            if k == 4
                f = paperFigure(1050, 415);
                plot_vivaldi_impedance(a.Zant);
            else
                f = paperFigure(950, 365);
                semilogy(1:size(a.Zant, 1), abs(a.Zant(:, 1)), '.-', 'LineWidth', 1.25);
                grid on;
                xlabel('Port index n');
                ylabel('|Z(n,1)| (\Omega)');
            end
            finish(f, output, [names{k} '_Z']);
            if ismember(k, [2 3 4])
                fields = load(source, 'FieldV');
                patterns(fields.FieldV, output, names{k});
            end
        end
    end
    fprintf('Figures saved in %s\n', output);
end

function map(d, samples, name, output, k)
    if k == 1
        currents.Receive = samples;
        currents.Transmit = [];
        J = GetCurCentroids(d.Geom, d.Mesh, d.Const, currents, d.CBFM, false, 1);
        samples = J.Receive(:, :, 1);
    end
    vertices = [d.Geom.x d.Geom.y d.Geom.z];
    faces = d.Mesh.tri;
    amplitude = sqrt(sum(abs(samples).^2, 2));
    assert(size(faces, 1) == numel(amplitude) && all(isfinite(amplitude)));
    if d.Const.InfGndPlane
        faces(d.Mesh.GNDtriIndex, :) = [];
        amplitude(d.Mesh.GNDtriIndex) = [];
    end
    values = 20 * log10(max(amplitude, realmin));
    peak = max(values);
    offsets = [0 0 0];
    if k == 5
        offsets = [offsets; d.Array.SubarrayOffsetPositions];
    end
    if k == 1 || k == 6
        f = paperFigure(780, 650);
    else
        f = paperFigure(1120, 360);
    end
    hold on;
    for n = 1:size(offsets, 1)
        p = patch('Faces', faces, 'Vertices', vertices + offsets(n, :), ...
                  'FaceVertexCData', values, 'FaceColor', 'flat', 'EdgeColor', 'none');
        if k == 1
            p.EdgeColor = [0.2 0.25 0.3];
            p.LineWidth = 0.3;
        end
    end
    axis equal tight;
    if k == 1 || k == 6
        view(2);
    elseif k == 2
        view(-15, 20);
    else
        view(90, 0);
    end
    xlabel('x (m)');
    ylabel('y (m)');
    zlabel('z (m)');
    colormap(turbo(256));
    limits = [40 65 65 65 65 75];
    clim([peak - limits(k), peak]);
    bar = colorbar;
    bar.Label.String = '|J| (dB A/m)';
    finish(f, output, [name '_current']);
end

function plotCuts(cuts, output)
    f = paperFigure(1020, 405);
    tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for j = 1:2
        nexttile;
        indices = (j - 1) * numel(cuts.X) + (1:numel(cuts.X));
        position = cuts.X;
        if j == 2
            position = cuts.Y;
        end
        plot(position, 120 * pi * abs(cuts.Jtrue(indices, 1)), '-o', ...
             position, 120 * pi * abs(cuts.Japprox(indices, 1)), '--s', 'LineWidth', 1.3);
        grid on;
        labels = {'x (m)', 'y (m)'};
        xlabel(labels{j});
        ylabel('|J_x| / |H^{inc}|');
        legend('Full MoM', 'CBFM', 'Location', 'best');
    end
    finish(f, output, 'SquarePlate_cuts');
end

function patterns(field, output, name)
    theta = rad2deg(field.THETA(:, 1));
    phi = rad2deg(field.PHI(1, :));
    count = size(field.E, 4);
    gain = reshape(sqrt(sum(abs(field.E).^2, 3)), numel(theta), numel(phi), count);
    gain = 20 * log10(max(gain ./ reshape(field.GainNormFactor, 1, 1, []), eps));
    f = paperFigure(1050, 415);
    tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for angle = [0 90]
        nexttile;
        [~, a] = min(abs(phi - angle));
        [~, b] = min(abs(phi - angle - 180));
        cut = [flipud(gain(:, b, :)); gain(2:end, a, :)];
        plot([-flipud(theta); theta(2:end)], reshape(cut, [], count), 'LineWidth', 1.1);
        grid on;
        xlim([-180 180]);
        ylim([-60 15]);
        xlabel('\theta (degrees)');
        ylabel('Gain (dBi)');
        title(sprintf('Azimuth %d degrees', angle));
    end
    finish(f, output, [name '_patterns']);
end

function f = paperFigure(width, height)
    f = figure('Visible', 'off', 'Color', 'white', 'Units', 'pixels', ...
               'Position', [30 30 width height]);
    if isprop(f, 'Theme')
        f.Theme = 'light';
    end
    set(f, 'DefaultAxesFontSize', 13);
end

function finish(f, output, name)
    cleanup = onCleanup(@() close(f));
    exportgraphics(f, fullfile(output, [name '.png']), 'Resolution', 180, 'BackgroundColor', 'white');
end

function restoreSession(previous, oldPath)
    cd(previous);
    path(oldPath);
end
