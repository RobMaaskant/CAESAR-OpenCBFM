function [Polygons, PortPosition, ResolutionBoundaryNodes, CellSize] = BuildVivaldi(VivaldiParam)
    %
    % Template to generate a single Vivaldi element
    %
    % USAGE:
    %
    % [Polygons,PortPosition,ResolutionBoundaryNodes,CellSize]=BuildVivaldi(VivaldiParam)
    %
    %
    %               |<--------------W---------------->|
    %                   |<----------Ha----------->|
    %
    %                __                             __ _ _ _ _
    %               |   \                         /   |   ^
    %               |     \          ^z         /     |   !
    %               |       \        !        /       |   !         Port Size:
    %               |        \       !       /        |   !      _  ________
    %               |         \      !      /         |   !      ^ |        |
    %               |         \Ra    !      /         |   !PortHeight  o P  |
    %               |          \     !     /          |   !     _v_|________|
    %               |           \    !    /           |   !        |<------>|
    %               |            \   !   /            |   !         SlotWidth
    %               |             \  !  /             |   !
    %     z=0  _ _ _|_ _ _ _ _ _ _\  !  /     _ _ _   |   H
    %               |             |     |       ^     |   !
    %               |             |__ __|       |     |   !
    %    _ _ _ _ _ _|_ _ _ _ _ _ _|__o P|      Ls     |   !
    %     ^         |             |_____|       |     |   !
    % DistPortCavity|             |     |       v     |   !
    %    _v_ _ _ _ _|_ _ _ _ _ __ |     |     - - -   |   !
    %     ^         |            /       \            |   !
    %     D         |           |         |           |   !
    %     v _ _ _ _ |_ _ _ _ _ _ \ _____ /            |   !
    %     ^         |             !     !             |   !
    %     !         |             !     !             |   !
    %    Lg         |             !<--->!             |   !
    %     !         |               Wsl               |   !
    %     v _ _ _ _ |_________________________________|_ _v_ _
    %
    %           ---------------------+-------------------------->y
    %                              O ! y=0
    %
    % INPUTS:
    %
    % VivaldiParam.Ra                               Exponential opening rate [1/m]
    % VivaldiParam.Ha                               Width of the antenna aperture [m]
    % VivaldiParam.W                                Total width of the element [m]
    % VivaldiParam.Wsl                              Slotwidth [m]
    % VivaldiParam.H                                Total height of the element [m]
    % VivaldiParam.Lg                               Distance between the bottom of the Vivaldi and the
    % bottom of the cavity [m]
    % VivaldiParam.CavityShape                      'Circular' or 'Square'
    % VivaldiParam.D                                Diameter of the circular cavity [m]
    % VivaldiParam.Ls                               Length of the non-tapered slotline section [m]
    % VivaldiParam.PortHeight                       Height of the port polygon [m]
    % VivaldiParam.DistPortCavity                   Distance between the top of the cavity and the
    % centre of the port [m]
    % VivaldiParam.t                                Metal thickness, folded edge cell width to simulate
    % thickness of the metal, zero for no edge cells [m]
    % VivaldiParam.CellSizeVivaldi                  CellSize of the Vivaldi polygon [m]
    % VivaldiParam.ResolutionBoundaryNodesVivaldi   ResolutionBoundaryNodes of Vivaldi polygon [m]
    %
    % When Ls=0, the port will be positioned in the tapered slotline.
    %
    % OUTPUTS:
    %
    % Polygons                  Matrix with polygons
    % PortPosition              Port position vector
    % ResolutionBoundaryNodes   ResolutionBoundaryNodes vector
    % CellSize                  CellSize vector

    % 30-03-2006, Elena Redkina, creation
    % 12-03-2008, Wim van Cappellen, added flexibility

    Ra = VivaldiParam.Ra;
    Ha = VivaldiParam.Ha;
    W = VivaldiParam.W;
    Wsl = VivaldiParam.Wsl;
    H = VivaldiParam.H;
    Lg = VivaldiParam.Lg;
    CavityShape = VivaldiParam.CavityShape;
    D = VivaldiParam.D;
    Ls = VivaldiParam.Ls;
    PortHeight = VivaldiParam.PortHeight;
    DistPortCavity = VivaldiParam.DistPortCavity;
    t = VivaldiParam.t;
    CellSizeVivaldi = VivaldiParam.CellSizeVivaldi;
    ResolutionBoundaryNodesVivaldi = VivaldiParam.ResolutionBoundaryNodesVivaldi;

    Polygons = [];
    ResolutionBoundaryNodes = [];
    CellSize = [];

    % Calculate parameters of the exponential function for the tapered slot
    z1 = 0;
    y1 = Wsl / 2;
    z2 = H - Lg - D - Ls;
    y2 = Ha / 2;

    Den = exp(Ra * z2) - exp(Ra * z1);
    c1 = (y2 - y1) / Den;
    c2 = (y1 * exp(Ra * z2) - y2 * exp(Ra * z1)) / Den;

    n = 1;
    zSlot(1) = z2; % Points along the z-axis for the taper should have a non-linear distribution
    while zSlot > 0
        n = n + 1;
        zSlot(n) = zSlot(n - 1) - ResolutionBoundaryNodesVivaldi / sqrt(1 + (c1 * Ra * exp(Ra * ...
                                                                                           zSlot(n - 1)))^2);
    end
    zSlot(end) = 0;
    if (zSlot(end) - zSlot(end - 1)) < (ResolutionBoundaryNodesVivaldi / 2)
        zSlot(end - 1) = [];
    end

    PortZ1 = DistPortCavity - Ls - PortHeight / 2;
    PortZ2 = PortZ1 + PortHeight;
    if DistPortCavity > Ls % If port is in tapered slot then add vertices for port.
        % Remove vertices in port (if any)
        index = find((zSlot >= PortZ1) & (zSlot <= PortZ2));
        if ~isempty(index)
            zSlot(index) = [];
        end
        % Add port vertices
        zSlot = fliplr(sort([zSlot PortZ1 PortZ2])).';
        PortY1 = c1 * exp(Ra * PortZ1) + c2;
        PortY2 = c1 * exp(Ra * PortZ2) + c2;
    else % If port is in slotline section then add vertices for port.
        PortY1 = Wsl / 2;
        PortY2 = PortY1;
        zSlot = zSlot.';
    end
    PortPolygon = [0 PortY1 PortZ1; ...
                   0 PortY2 PortZ2; ...
                   0 -PortY2 PortZ2; ...
                   0 -PortY1 PortZ1];
    PortPosition = [0 0 (PortZ1 + PortZ2) / 2];

    % Calculate exponential taper
    ySlotRight = c1 * exp(Ra * zSlot) + c2;

    % Add flat tops
    if W > Ha
        if t > 0
            % Add extra vertex at edgeCellThickness away from the vertical edge to
            % avoid overlapping polygons at connection point of vivaldis.
            zSlot = [-Ls - D - Lg; -Ls - D - Lg; H - Ls - D - Lg; H - Ls - D - Lg; zSlot];
            ySlotRight = [0; W / 2; W / 2; W / 2 - t; ySlotRight];
        else
            zSlot = [-Ls - D - Lg; -Ls - D - Lg; H - Ls - D - Lg; zSlot];
            ySlotRight = [0; W / 2; W / 2; ySlotRight];
        end
    else
        if t > 0
            error('Not yet implemented');
        else
            zSlot = [-Ls - D - Lg; -Ls - D - Lg; H - Ls - D - Lg; zSlot];
            ySlotRight = [0; W / 2; W / 2; ySlotRight];
        end
    end

    % Construct cavity
    switch CavityShape
        case 'Circular'
            AlphaOffset = asin(Wsl / D);
            DeltaAlpha = 2 * ResolutionBoundaryNodesVivaldi / D;
            Phi = (AlphaOffset:DeltaAlpha:pi).';
            if Ls == 0
                Phi(1) = []; % Point already present on taper
            end
            zOffset = Ls + Wsl * 0.5 / tan(AlphaOffset);
            yCavityRight = D / 2 * sin(Phi);
            zCavity = D / 2 * cos(Phi) - zOffset;
            yCavityRight(end + 1) = 0;
            zCavity(end + 1) = -zOffset - D / 2;
        case 'Square'
            if Ls == 0
                yCavityRight = [D / 2; D / 2; 0]; % Point already present on taper
                zCavity = [-Ls; -Ls - D; -Ls - D];
            else
                yCavityRight = [Wsl / 2; D / 2; D / 2; 0];
                zCavity = [-Ls; -Ls; -Ls - D; -Ls - D];
            end
    end

    % Combine all sections of Vivaldi polygon
    zVivaldiRight = [zSlot; zCavity];
    yVivaldiRight = [ySlotRight; yCavityRight];
    xVivaldiRight = zeros(size(yVivaldiRight));

    [Polygons, ResolutionBoundaryNodes, CellSize] = ...
        AddPolygon([xVivaldiRight yVivaldiRight zVivaldiRight], ResolutionBoundaryNodesVivaldi, ...
                   CellSizeVivaldi, Polygons, ResolutionBoundaryNodes, CellSize);
    [Polygons, ResolutionBoundaryNodes, CellSize] = ...
        AddPolygon([xVivaldiRight -yVivaldiRight zVivaldiRight], ResolutionBoundaryNodesVivaldi, ...
                   CellSizeVivaldi, Polygons, ResolutionBoundaryNodes, CellSize);

    %% Attach folded edges
    if W > Ha
        if t > 0
            for n = -1:2:1 % Two halfs of a Vivaldi
                % No folded edges along the vertical sides of the element
                for index = 4:length(yVivaldiRight) - 1
                    RightEdgePolygon = [0 n * yVivaldiRight(index) zVivaldiRight(index); ...
                                        -t n * yVivaldiRight(index) zVivaldiRight(index); ...
                                        -t n * yVivaldiRight(index + 1)  zVivaldiRight(index + 1); ...
                                        0 n * yVivaldiRight(index + 1)  zVivaldiRight(index + 1)];
                    [Polygons, ResolutionBoundaryNodes, CellSize] = AddPolygon(RightEdgePolygon, ...
                                                                               ResolutionBoundaryNodesVivaldi, CellSizeVivaldi, Polygons, ...
                                                                               ResolutionBoundaryNodes, CellSize);
                end
            end
        end
    else
        error('Not yet implemented. Solve by using flat tops with a minimum width of edgeCellThickness.');
    end

    % Add port polygon
    [Polygons, ResolutionBoundaryNodes, CellSize] = AddPolygon(PortPolygon, 1e15, 1e15, Polygons, ...
                                                               ResolutionBoundaryNodes, CellSize);

    % Helper functions

function [Polygons, ResolutionBoundaryNodes, CellSize] = ...
    AddPolygon(NewPolygon, ResBoundNodesPolygon, CellSizePolygon, Polygons, ResolutionBoundaryNodes, ...
               CellSize)

    if ~isempty(Polygons)
        NoOfPolygons = Polygons(end, 4);
    else
        NoOfPolygons = 0;
    end
    Polygons = [Polygons; NewPolygon (NoOfPolygons + 1) * ones(size(NewPolygon, 1), 1)];
    ResolutionBoundaryNodes = [ResolutionBoundaryNodes; ResBoundNodesPolygon];
    CellSize = [CellSize; CellSizePolygon];
