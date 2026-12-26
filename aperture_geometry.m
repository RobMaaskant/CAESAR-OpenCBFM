function [block, xy] = aperture_geometry(kind, radius)
    % Integer radius in lattice steps. All dimensions below are in metres.
    validateattributes(radius, {'double'}, {'integer', 'scalar', '>=', 1, '<=', 10});
    [x, y] = meshgrid(-radius:radius);
    if any(strcmp(kind, {'loops', 'denseLoops'}))
        % Horizontal rectangular loop. Split the bottom strip at the feed.
        polygons = [strip(-.22, 0, -.02, .02, .50, 1)
                    strip(0, .22, -.02, .02, .50, 2)
                    strip(-.22, .22, .42, .46, .50, 3)];
        for side = [-1 1]
            % Matching vertices along the inner edges of the two side rails.
            rail = [.22 -.02; .26 -.02; .26 .46; .22 .46; .22 .42; .22 .02];
            polygons = [polygons; side * rail(:, 1), rail(:, 2), ...
                        .50 * ones(6, 1), (4 + (side > 0)) * ones(6, 1)];
        end
        keep = true(size(x));
        pitch = 1.50;
        if strcmp(kind, 'denseLoops'), pitch = 0.80; end
    elseif strcmp(kind, 'directors')
        % Driven strip and two shorter parasitic strips along +z.
        polygons = [strip(-.46, 0, -.02, .02, .50, 1)
                    strip(0, .46, -.02, .02, .50, 2)
                    strip(-.42, .42, -.02, .02, .84, 3)
                    strip(-.39, .39, -.02, .02, 1.18, 4)];
        keep = x.^2 + y.^2 <= radius^2;
        pitch = 1.05;
    else
        error('Choose loops, denseLoops or directors.');
    end
    xy = pitch * [x(keep), y(keep)];
    block.Polygons = polygons;
    block.BlockArrayPositions = [xy, zeros(size(xy, 1), 1)];
    block.Ports = [0 0 .50];
    block.CellSize = .065;
    block.ResolutionBoundaryNodes = .065;
end

function p = strip(a, b, c, d, z, id)
    p = [a c z id; b c z id; b d z id; a d z id];
end
