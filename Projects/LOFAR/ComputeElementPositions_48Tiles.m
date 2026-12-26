function [X, Y] = ComputeElementPositions_48Tiles(dT, de, Tl)

    % dT: distance between the Tiles,
    % de: distance between the elements
    % Tl: the Tile length

    x0 = (dT + de) / 2;
    x1 = [x0 x0 + de x0 + 2 * de x0 + 3 * de];

    x = [repmat(x1, [1, 4])];
    y = [x0 * ones(1, 4) (x0 + de) * ones(1, 4) (x0 + 2 * de) * ones(1, 4) (x0 + 3 * de) * ones(1, 4)];

    X1 = [repmat(x, [1, 4]) repmat(x + ones(1, 16) * (Tl + dT), [1, 4]) repmat(x + ones(1, 16) * 2 * ...
                                                                               (Tl + dT), [1, 2]) repmat(x + ones(1, 16) * 3 * (Tl + dT), [1, 2])];
    Y1 = [y y + ones(1, 16) * (Tl + dT) y + ones(1, 16) * 2 * (Tl + dT) y + ones(1, 16) * 3 * (Tl + dT) ...
          y y + ones(1, 16) * (Tl + dT) y + ones(1, 16) * 2 * (Tl + dT) y + ones(1, 16) * 3 * (Tl + dT) ...
          y y + ones(1, 16) * (Tl + dT) ...
          y y + ones(1, 16) * (Tl + dT)];

    % The coordinates of all the elements

    X = [X1 (-1) * X1 (-1) * X1 X1].';
    Y = [Y1 Y1 (-1) * Y1 (-1) * Y1].';

    return
