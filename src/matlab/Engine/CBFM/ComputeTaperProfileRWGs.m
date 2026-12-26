function RWGTaper = ...
    ComputeTaperProfileRWGs(BlockNo, Mesh, Geom, Radius, TaperType, Offset, PlotTaper, ProjectPath, ...
                            OutputDirName)

    cd(ProjectPath);
    cd([OutputDirName '/Temp']);
    load BlockAndPolygonData TrianglesPerBlock CBFBlocks;
    cd(ProjectPath);

    NumberOfRWGs = size(Mesh.RWG, 1);
    NumberOfTriInMainBlock = length(find(TrianglesPerBlock == CBFBlocks(BlockNo)));
    if TaperType == 2
        RWGsInsideMainBlock = find(sum(ismember(Mesh.RWG(:, 5:6), [1:NumberOfTriInMainBlock]), 2) == 2);
        % Including connection RWGs
        RWGsInsideMainBlockAndCon = find(sum(ismember(Mesh.RWG(:, [2 4]), Mesh.RWG(RWGsInsideMainBlock, ...
                                                                                   [1 2 3 4])), 2) == 2);
        ConnectionRWGs = setxor(RWGsInsideMainBlockAndCon, RWGsInsideMainBlock);
        RWGTaper = zeros(NumberOfRWGs, 1);
        RWGTaper(RWGsInsideMainBlock) = 1;
        for n = 1:length(ConnectionRWGs)
            RWGTaper(ConnectionRWGs(n)) = 1 / (length(find(ismember(Mesh.rCommonEdge, ...
                                                                    Mesh.rCommonEdge(ConnectionRWGs(n), :), 'rows'))) + 1);
        end
    else
        RWGsInsideMainBlock = find(sum(ismember(Mesh.RWG(:, 5:6), [1:NumberOfTriInMainBlock]), 2) == 2);
        % may also include some connection RWGs on boundaries still
        RWGsOutsideMainBlock = find(sum(~ismember(Mesh.RWG(:, 5:6), [1:NumberOfTriInMainBlock]), 2) == 2);
        RWGsOnBoundaries = setxor([1:NumberOfRWGs].', [RWGsInsideMainBlock; RWGsOutsideMainBlock]);
        CommonEdgeNodes = unique(Mesh.RWG(RWGsOnBoundaries, [2 4]));
        Index = find(sum(ismember(Mesh.RWG(RWGsOutsideMainBlock, [2 4]), CommonEdgeNodes), 2) == 2);
        RWGsOnBoundaries = [RWGsOnBoundaries; RWGsOutsideMainBlock(Index)];
        RWGsOutsideMainBlock(Index) = [];
        rCommonEdgeInsideBlock = Mesh.rCommonEdge(RWGsInsideMainBlock, :);
        rCommonEdgeOnBoundaries = Mesh.rCommonEdge(RWGsOnBoundaries, :);
        rCommonEdgeOutsideBlock = Mesh.rCommonEdge(RWGsOutsideMainBlock, :);
        Dist = zeros(NumberOfRWGs, 1);
        NumberOfRWGsOutsideMainBlock = length(RWGsOutsideMainBlock);
        NumberOfRWGsInsideMainBlock = length(RWGsInsideMainBlock);
        NumberOfRWGsOnBoundaries = length(RWGsOnBoundaries);
        if NumberOfRWGsOutsideMainBlock
            for n = 1:NumberOfRWGsInsideMainBlock
                Diff = repmat(rCommonEdgeInsideBlock(n, :), NumberOfRWGsOnBoundaries, 1) - ...
                    rCommonEdgeOnBoundaries;
                Dist(RWGsInsideMainBlock(n)) = -min(sqrt(Diff(:, 1).^2 + Diff(:, 2).^2 + Diff(:, 3).^2));
            end
            NonTaperedRWGs = find(Dist < -Offset);
            SplitFactor = zeros(NumberOfRWGsOutsideMainBlock, 1);
            for n = 1:NumberOfRWGsOutsideMainBlock
                Diff = repmat(rCommonEdgeOutsideBlock(n, :), NumberOfRWGsOnBoundaries, 1) - ...
                    rCommonEdgeOnBoundaries;
                Temp = sqrt(Diff(:, 1).^2 + Diff(:, 2).^2 + Diff(:, 3).^2);
                minTemp = min(Temp);
                Dist(RWGsOutsideMainBlock(n)) = minTemp;
                SplitFactor(n) = sum(Temp == minTemp); % Compute jump in taper function at junctions
            end
            for n = 1:NumberOfRWGsOnBoundaries
                Diff = repmat(rCommonEdgeOnBoundaries(n, :), NumberOfRWGsOnBoundaries, 1) - ...
                    rCommonEdgeOnBoundaries;
                Temp = sqrt(Diff(:, 1).^2 + Diff(:, 2).^2 + Diff(:, 3).^2);
                minTemp = min(Temp);
                % Compute jump in taper function at junctions
                SplitFactor = [SplitFactor; sum(Temp == minTemp)];
            end
            RWGTaper = 1 - (Dist + Offset) / Radius;
            RWGsOutsideRadius = find(Dist > (Radius - Offset));
            RWGTaper(RWGsOutsideRadius) = 0;
            RWGTaper(NonTaperedRWGs) = 1;
            % Window function splits at connection!
            RWGTaper([RWGsOutsideMainBlock; RWGsOnBoundaries]) = RWGTaper([RWGsOutsideMainBlock; ...
                                                                           RWGsOnBoundaries]) ./ SplitFactor;

            if PlotTaper
                figure;
                stem3(Mesh.rCommonEdge(:, 1), Mesh.rCommonEdge(:, 2), RWGTaper);
                title('Window Function for RWG Expansion Coefficients', 'FontSize', 12, 'FontWeight', ...
                      'bold');
                xlabel('x    [m]', 'FontSize', 12, 'FontWeight', 'bold');
                ylabel('y    [m]', 'FontSize', 12, 'FontWeight', 'bold');
                zlabel('w_{n}    [-]', 'FontSize', 12, 'FontWeight', 'bold');
                set(gca, 'FontSize', 12);
                set(gca, 'FontWeight', 'bold');
            end
        else
            RWGTaper = ones(NumberOfRWGsInsideMainBlock, 1);
        end
    end

    return
