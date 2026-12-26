function TriangleTaper = ...
    ComputeTaperProfileTriangles(BlockNo, Mesh, Geom, Radius, RollOffExponent, Offset, ProjectPath, ...
                                 OutputDirName)

    cd(ProjectPath);
    cd([OutputDirName '/Temp']);
    load BlockAndPolygonData TrianglesPerBlock;
    cd(ProjectPath);

    NumberOfTri = size(Mesh.tri, 1);
    NumberOfTriInsideMainBlock = length(find(TrianglesPerBlock == BlockNo));
    NumberOfTriOutsideMainBlock = NumberOfTri - NumberOfTriInsideMainBlock;
    NodesInsideMainBlock = Mesh.rc(1:NumberOfTriInsideMainBlock, :);
    NodesOutsideMainBlock = Mesh.rc(NumberOfTriInsideMainBlock + 1:end, :);
    Dist = zeros(NumberOfTri, 1);
    if NumberOfTriOutsideMainBlock
        for NodeCount = 1:size(NodesInsideMainBlock, 1)
            Refnodes = repmat(NodesInsideMainBlock(NodeCount, :), NumberOfTriOutsideMainBlock, 1);
            Diff = NodesOutsideMainBlock - Refnodes;
            Dist(NodeCount) = -min(sqrt(Diff(:, 1).^2 + Diff(:, 2).^2 + Diff(:, 3).^2));
        end
        NonTaperedTri = find(Dist < -Offset);
        for NodeCount = 1:size(NodesOutsideMainBlock, 1)
            Refnodes = repmat(NodesOutsideMainBlock(NodeCount, :), NumberOfTriInsideMainBlock, 1);
            Diff = NodesInsideMainBlock - Refnodes;
            Dist(NodeCount + NumberOfTriInsideMainBlock) = min(sqrt(Diff(:, 1).^2 + Diff(:, 2).^2 + ...
                                                                    Diff(:, 3).^2));
        end
        if Radius
            TriangleTaper = (0.5 + 0.5 * cos((Dist + Offset) * (pi / Radius))).^RollOffExponent;
        else
            TriangleTaper = ones(size(Dist, 1), size(Dist, 2));
        end
        TrianglesOutsideRadius = find(Dist >= (Radius - Offset));
        TriangleTaper(NonTaperedTri) = 1;
        TriangleTaper(TrianglesOutsideRadius) = 0;
    else
        TriangleTaper = ones(size(Dist));
    end

    return
