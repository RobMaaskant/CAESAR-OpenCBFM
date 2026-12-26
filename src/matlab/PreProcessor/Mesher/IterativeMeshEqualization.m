function PolygonNodes3D = ...
    IterativeMeshEqualization(Tri, PolygonNodes3D, BoundaryNodes3D, NumberOfIterations)

    for NoOfIter = 1:NumberOfIterations
        for n = 1:size(PolygonNodes3D, 1)
            [a, b] = find(Tri == n);
            NodesUnderTest = Tri(a, :);
            NeighbouringNodes = unique(NodesUnderTest(find(NodesUnderTest ~= n))); % Find neighbouring nodes
            NoOfNeighbouringNodes = size(NeighbouringNodes, 1);
            DiffVec = [PolygonNodes3D(n, 1) - BoundaryNodes3D(:, 1) ...
                       PolygonNodes3D(n, 2) - BoundaryNodes3D(:, 2) ...
                       PolygonNodes3D(n, 3) - BoundaryNodes3D(:, 3)];
            Diff = DiffVec(:, 1).^2 + DiffVec(:, 2).^2 + DiffVec(:, 3).^2;
            if sum(Diff < 1e-20, 1) == 0 % Node under test not a boundary node?
                Normals = [];
                if NoOfNeighbouringNodes > 2
                    for m = 2:NoOfNeighbouringNodes
                        NormalToPlane = [0 0 0];
                        Count = 1;
                        while NormalToPlane == [0 0 0]
                            NormalToPlane = VectorProduct(PolygonNodes3D(NeighbouringNodes(Count), ...
                                                                         1:3) - PolygonNodes3D(n, 1:3), ...
                                                          PolygonNodes3D(NeighbouringNodes(m), 1:3) - ...
                                                          PolygonNodes3D(n, 1:3));
                            Count = Count + 1;
                        end
                        NormalToPlane = NormalToPlane ./ norm(NormalToPlane, 2);
                        Normals = [Normals; abs(NormalToPlane)];
                    end
                    Test = sum(sum(repmat(Normals(1, :), size(Normals, 1), 1) == Normals, 1), 2);
                    if Test == (NoOfNeighbouringNodes - 1) * 3 % All neighbouring vertices in one plane?
                        % Refine Mesh,
                        PolygonNodes3D(n, 1:3) = sum(PolygonNodes3D(NeighbouringNodes, 1:3), ...
                                                     1) ./ NoOfNeighbouringNodes;
                        % put this node in centroid of surrounding neighbouring
                        % nodes
                    end
                end
            end
        end
    end

    return
