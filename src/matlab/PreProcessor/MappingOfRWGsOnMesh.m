function MappedRWGs = MappingOfRWGsOnMesh(OriginalRWGs, rOffset, AllTri, AllNodes)

    NodesRWGs = AllNodes(reshape(OriginalRWGs(:, 1:4), 1, 4 * size(OriginalRWGs, 1)), :);
    MappedNodes = [NodesRWGs(:, 1) + rOffset(1) NodesRWGs(:, 2) + rOffset(2) NodesRWGs(:, 3) + rOffset(3)];
    [a, NodeIndices] = ismember(single(MappedNodes), single(AllNodes), 'rows');
    ZeroNodes = find(NodeIndices == 0);
    if ~isempty(ZeroNodes)
        for n = 1:length(ZeroNodes)
            Diff = [MappedNodes(ZeroNodes(n), 1) - AllNodes(:, 1) ...
                    MappedNodes(ZeroNodes(n), 2) - AllNodes(:, 2) ...
                    MappedNodes(ZeroNodes(n), 3) - AllNodes(:, 3)];
            Index = find((Diff(:, 1).^2 + Diff(:, 2).^2 + Diff(:, 3).^2) < 1e-20);
            NodeIndices(ZeroNodes(n)) = Index;
        end
    end
    NodesUnderTest = AllNodes(NodeIndices, :);
    MappedNodeIndices = zeros(size(MappedNodes, 1), 1);
    for n = 1:size(MappedNodes, 1)
        Diff = [NodesUnderTest(:, 1) - MappedNodes(n, 1) NodesUnderTest(:, 2) - MappedNodes(n, 2)...
                NodesUnderTest(:, 3) - MappedNodes(n, 3)];
        Index = find((Diff(:, 1).^2 + Diff(:, 2).^2 + Diff(:, 3).^2) < 1e-20);
        MappedNodeIndices(n) = Index(1);
    end
    MappedNodeIndices = NodeIndices(MappedNodeIndices);
    MappedRWGs = reshape(MappedNodeIndices, length(MappedNodeIndices) / 4, 4);

    for n = 1:size(MappedRWGs, 1)
        Tmin = find(sum(AllTri == MappedRWGs(n, 1) | AllTri == MappedRWGs(n, 2) | AllTri == ...
                        MappedRWGs(n, 4), 2) == 3);
        Tplus = find(sum(AllTri == MappedRWGs(n, 2) | AllTri == MappedRWGs(n, 3) | AllTri == ...
                         MappedRWGs(n, 4), 2) == 3);
        MappedRWGs(n, 5:6) = [Tmin Tplus];
    end

    return
