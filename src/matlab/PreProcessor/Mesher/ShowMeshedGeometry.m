function ShowMeshedGeometry(Geom, Mesh, varargin)

    RWG = Mesh.RWG;
    NoOfGNDtri = length(Mesh.GNDtriIndex);
    Ports = Geom.Ports;
    RWGPortIndex = Geom.RWGPortIndex;
    Faces = Mesh.tri;
    Vertices = [Geom.x Geom.y Geom.z];

    % === Color Triangles (Ports, Gnd Connection, etc.) ===
    if nargin == 2
        FaceColor = repmat([0 1 0], size(Faces, 1), 1); % Metal is green
    else
        FaceColor = repmat(varargin{1}, size(Faces, 1), 1); % Metal has user defined color
    end
    % Ground Connection Triangles will be transparent (white)
    FaceColor(Mesh.GNDtriIndex, :) = repmat([1 1 1], NoOfGNDtri, 1);
    NumberOfPorts = size(RWGPortIndex, 2);
    if NumberOfPorts
        triPorts = [RWG(RWGPortIndex.', 5) RWG(RWGPortIndex.', 6)];
        % Color Ports red and blue, + and -, Tmin and Tplus
        FaceColor(triPorts(:, 2), :) = repmat([1 0 0], size(triPorts, 1), 1);
        FaceColor(triPorts(:, 1), :) = repmat([0 0 1], size(triPorts, 1), 1);
    end

    patch('Faces', Faces, 'Vertices', Vertices, 'FaceVertexCData', FaceColor, ...
          'FaceColor', 'flat');
    title('Geometry', 'FontSize', 12, 'FontWeight', 'bold');
    if NumberOfPorts && NumberOfPorts <= 32
        text(Geom.Ports(:, 1), Geom.Ports(:, 2), Geom.Ports(:, 3), num2str([1:size(Geom.Ports, 1)].'), ...
             'FontSize', 12, 'FontWeight', 'bold');
    end
    view(3);
    grid on;
    xlabel('x    [m]', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('y    [m]', 'FontSize', 12, 'FontWeight', 'bold');
    zlabel('z    [m]', 'FontSize', 12, 'FontWeight', 'bold');
    set(gca, 'FontSize', 12);
    set(gca, 'FontWeight', 'bold');
    daspect([1 1 1]);

    return
