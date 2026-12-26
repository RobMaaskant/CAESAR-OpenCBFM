function [Tri, Nodes] = RemoveNodesFromMesh(Tri, Nodes, RedundantNodeIndices)

    Index1 = [1:size(Nodes, 1)];
    Index2 = Index1;
    Index1(RedundantNodeIndices) = [];
    Index2(Index1) = [1:length(Index1)];
    Nodes(RedundantNodeIndices, :) = [];
    [Rows, Columns] = find(ismember(Tri, RedundantNodeIndices));
    Tri(Rows, :) = [];
    Tri = Index2(Tri);

    return
