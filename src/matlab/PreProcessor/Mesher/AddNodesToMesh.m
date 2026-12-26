function [Tri, Nodes, varargout] = AddNodesToMesh(Tri, Nodes, NodesToBeAdded, varargin)

    if nargin == 5
        RWGStruct = varargin{1};
        InfGndPlane = varargin{2};
    end
    for n = 1:size(NodesToBeAdded, 1)
        Node = NodesToBeAdded(n, :);
        Indices = tsearch3D(Tri, Nodes, Node);
        Triangles = Tri(Indices, :);
        Diff = [Nodes(:, 1) - Node(1) Nodes(:, 2) - Node(2) Nodes(:, 3) - Node(3)];
        NodeIndex = find((Diff(:, 1).^2 + Diff(:, 2).^2 + Diff(:, 3).^2) < 1e-20);
        if isempty(NodeIndex)
            Nodes = [Nodes; Node];
            NodeIndex = size(Nodes, 1);
        else
            [Rows, Columns] = find(Triangles == NodeIndex);
            Triangles(Rows, :) = [];
            Indices(Rows) = [];
        end
        if ~isempty(Indices)
            ExtraTriangles = [repmat(NodeIndex, 3 * size(Triangles, 1), 1) [Triangles(:, [1 2]); ...
                                                                            Triangles(:, [2 3]); Triangles(:, [1 3])]];
            r1 = Nodes(ExtraTriangles(:, 1), :);
            r2 = Nodes(ExtraTriangles(:, 2), :);
            r3 = Nodes(ExtraTriangles(:, 3), :);
            [A, N] = AreaNormalTriangle(r1, r2, r3);
            ExtraTriangles(find(A < 1e-10), :) = [];
            RedundantTriangles = Indices;
            Tri = [Tri; ExtraTriangles];
            if nargin == 5
                [ObsoleteRWGs, Column] = find(ismember(RWGStruct.RWG(:, [5 6]), Indices));
                TriIndex = setxor([RWGStruct.RWG(ObsoleteRWGs, 5); RWGStruct.RWG(ObsoleteRWGs, 6)], ...
                                  Indices);
                Mesh.tri = [Tri(TriIndex, :); ExtraTriangles];
                NodeIndex = unique(Mesh.tri);
                Nodes3D = Nodes(NodeIndex, :);
                Geom.x = Nodes3D(:, 1);
                Geom.y = Nodes3D(:, 2);
                Geom.z = Nodes3D(:, 3);
                a = zeros(max(max(Mesh.tri)), 1);
                a(NodeIndex) = 1:length(NodeIndex);
                Mesh.tri = a(Mesh.tri);
                Const.InfGndPlane = InfGndPlane;
                Mesh.r1 = Nodes3D(Mesh.tri(:, 1), :);
                Mesh.r2 = Nodes3D(Mesh.tri(:, 2), :);
                Mesh.r3 = Nodes3D(Mesh.tri(:, 3), :);
                Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
                Mesh = BuildListOfRWG(Const, Mesh, Geom);
                a = [TriIndex; ((size(Tri, 1) - size(ExtraTriangles, 1) + 1):size(Tri, 1)).'];
                RWGStruct.RWG = [RWGStruct.RWG; NodeIndex(Mesh.RWG(:, 1:4)) a(Mesh.RWG(:, 5:6))];
                RWGStruct.l = [RWGStruct.l; Mesh.l];
                RWGStruct.rCommonEdge = [RWGStruct.rCommonEdge; Mesh.rCommonEdge];
            end
            Index = 1:size(Tri, 1);
            Index2 = zeros(1, size(Tri, 1));
            Tri(RedundantTriangles, :) = [];
            if nargin == 5
                for n = 1:length(RedundantTriangles)
                    Index2 = Index2 + (Index > RedundantTriangles(n));
                end
                Index = Index - Index2;
                RWGStruct.RWG(ObsoleteRWGs, :) = [];
                RWGStruct.RWG(:, [5 6]) = Index(RWGStruct.RWG(:, [5 6]));
                RWGStruct.l(ObsoleteRWGs) = [];
                RWGStruct.rCommonEdge(ObsoleteRWGs, :) = [];
            end
        end
    end

    if nargin == 5
        varargout = {RWGStruct};
    end

    return
