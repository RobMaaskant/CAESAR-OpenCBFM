function J = GetSurfaceCurrentAtNodes(Geom, Mesh, In, SampleNodes)

    Nodes = [Geom.x Geom.y Geom.z];
    NoOfSamples = size(SampleNodes, 1);
    TriIndices = tsearch3D(Mesh.tri, Nodes, SampleNodes);
    J = zeros(NoOfSamples, 3);
    if size(TriIndices, 2) > 1
        disp('Error, one or more nodes are located on the boundaries of triangles but not inside triangles');
    else
        for n = 1:NoOfSamples
            TPlusRWGs = find(Mesh.RWG(:, 5) == TriIndices(n));
            NodesTPlus = Nodes(Mesh.RWG(TPlusRWGs, 1), :);
            TMinusRWGs = find(Mesh.RWG(:, 6) == TriIndices(n));
            NodesTMinus = Nodes(Mesh.RWG(TMinusRWGs, 3), :);
            JVec = [[SampleNodes(n, 1) - NodesTPlus(:, 1) SampleNodes(n, 2) - NodesTPlus(:, ...
                                                                                         2) SampleNodes(n, 3) - NodesTPlus(:, 3)]
                    [NodesTMinus(:, 1) - SampleNodes(n, 1) NodesTMinus(:, 2) - SampleNodes(n, ...
                                                                                           2) NodesTMinus(:, 3) - SampleNodes(n, 3)]];
            CurCoef = In([TPlusRWGs; TMinusRWGs]) .* [Mesh.l(TPlusRWGs); Mesh.l(TMinusRWGs)] / (2 * ...
                                                                                                Mesh.A(TriIndices(n)));
            J(n, :) = sum([CurCoef .* JVec(:, 1) CurCoef .* JVec(:, 2) CurCoef .* JVec(:, 3)], 1);
        end
    end

    return
