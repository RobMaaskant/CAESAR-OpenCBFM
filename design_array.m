function [Z, folder, xy] = design_array(layout, pitch, plots)
    % DESIGN_ARRAY Create a planar array from a named layout or N-by-2 coordinates.
    %   design_array('grid', 0.9) centres a 3-by-3 grid on feed pair 1/2.
    %   design_array('irregular', 1) uses unequal angular intervals.
    %   design_array('ring', 1) places six sites at a radius of 1 m.
    %   design_array([0 0; 1 0; 0 1]) uses physical positions in metres.
    if nargin < 1, layout = 'grid'; end
    if nargin < 2, pitch = []; end
    if nargin < 3, plots = true; end
    if isnumeric(layout)
        assert(isempty(pitch), 'Physical coordinates already include spacing. Use [] for pitch.');
        xy = layout;
        validateattributes(xy, {'double'}, {'real', 'finite', '2d', 'ncols', 2, 'nonempty'});
    else
        if isempty(pitch), pitch = 1; end
        validateattributes(pitch, {'double'}, {'real', 'scalar', 'positive', 'finite'});
        switch lower(layout)
            case 'grid'
                [x, y] = meshgrid(-1:1);
                xy = pitch * [x(:), y(:)];
                xy = xy([5 1:4 6:9], :);
            case 'irregular'
                % Fixed angles keep all sites on the same circle.
                phi = [0 54 125 181 237 306].';
                xy = pitch * [cosd(phi), sind(phi)];
            case 'ring'
                phi = (0:60:300).';
                xy = pitch * [cosd(phi), sind(phi)];
            otherwise
                error('Choose grid, ring, irregular or a matrix of [x y] coordinates in metres.');
        end
    end

    folder = run_cbfm('HBA_CBFM', false, xy);
    result = load(fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat'), 'Zant', 'Geom');
    Z = result.Zant;
    assert(isequal(size(Z), [2 2] * size(xy, 1)));
    assert(max(abs(result.Geom.Ports(:, 1:2) - repelem(xy, 2, 1)), [], 'all') < 1e-7);
    check_port_passivity(Z);
    fprintf('Z11 %.5f %+.5fj ohm\n', real(Z(1, 1)), imag(Z(1, 1)));
    if plots
        figure('Name', 'Planar array at 150 MHz', 'Color', 'w');
        tiledlayout(1, 2);
        nexttile;
        scatter(xy(:, 1), xy(:, 2), 90, abs(Z(1:2:end, 1)), 'filled');
        axis equal;
        grid on;
        xlabel('x (m)'); ylabel('y (m)');
        title('Odd ports, |Z(n, 1)| in ohms');
        colorbar;
        nexttile;
        imagesc(abs(Z));
        axis image;
        colorbar;
        xlabel('Port'); ylabel('Port');
        title('|Z| in ohms');
    end
end
