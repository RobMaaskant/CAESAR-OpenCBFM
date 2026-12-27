function [x, current] = plate_interface_trace(Geom, Mesh, coefficients, spacing)
    % Sample both sides of each interior grid crossing on the symmetry cuts.
    % Average complex traces before taking magnitudes. At the two physical
    % edges retain only interior limits. Rows contain the x cut then y cut.
    x = linspace(-0.5, 0.5, round(1 / spacing) + 1).';
    n = numel(x);
    current = zeros(2 * n, 3);
    for side = [-1 1]
        along = x + side * 2e-8;
        along([1 end]) = [-0.5 + 2e-8; 0.5 - 2e-8];
        for bank = [-1 1]
            across = bank * 1e-8 * ones(n, 1);
            points = [along across; across along];
            points(:, 3) = 0;
            current = current + GetSurfaceCurrentAtNodes(Geom, Mesh, coefficients, points) / 4;
        end
    end
end
