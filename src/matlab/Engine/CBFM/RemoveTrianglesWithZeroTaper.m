function [Mesh, Geom, TriangleTaper, GlobalRWGIndex] = ...
    RemoveTrianglesWithZeroTaper(TriangleTaper, Mesh, Geom, GlobalRWGIndex)

    NumberOfRWG = size(Mesh.RWG, 1);
    NumberOfTriangles = size(Mesh.tri, 1);
    UsefulRWGs = find(sum(ismember(Mesh.RWG(:, 5:6), find(TriangleTaper ~= 0)), 2) == 2);
    % UsefulRWGs=find(sum(ismember(Mesh.RWG(:,5:6),find(TriangleTaper~=0)),2)>=1);
    UsefulTriangles = Mesh.RWG(UsefulRWGs, 5:6);
    ObsoleteTriangles = setxor(1:NumberOfTriangles, reshape(UsefulTriangles, ...
                                                            size(UsefulTriangles, 1) * ...
                                                            size(UsefulTriangles, 2), 1));
    TriangleTaper(ObsoleteTriangles) = 0; % Extra triangles removed because they don't form RWGs
    ObsoleteNodes = unique(Mesh.tri(ObsoleteTriangles, :));
    Mesh.tri(ObsoleteTriangles, :) = [];
    Index = find(~ismember(ObsoleteNodes, Mesh.tri));
    ObsoleteNodes = ObsoleteNodes(Index);
    ObsoleteRWGs = find(sum(ismember(Mesh.RWG(:, 5:6), ObsoleteTriangles), 2) > 0);
    GlobalRWGIndex(ObsoleteRWGs, :) = [];
    Mesh.RWG(ObsoleteRWGs, :) = [];
    PolygonNodes3D = [Geom.x Geom.y Geom.z];
    PolygonNodes3D(ObsoleteNodes, :) = [];
    Index = 1:size(Geom.x, 1);
    Index(ObsoleteNodes) = [];
    a = zeros(size(Geom.x, 1), 1);
    a(Index) = 1:length(Index);
    Mesh.tri = a(Mesh.tri);
    Mesh.RWG(:, 1:4) = a(Mesh.RWG(:, 1:4));
    Index = 1:NumberOfTriangles;
    Index(ObsoleteTriangles) = [];
    a = zeros(NumberOfTriangles, 1);
    a(Index) = 1:size(Mesh.tri, 1);
    Mesh.RWG(:, 5:6) = a(Mesh.RWG(:, 5:6));
    Index = find(ismember(Mesh.GNDtriIndex, ObsoleteTriangles));
    Mesh.GNDtriIndex(Index) = [];
    Mesh.GNDtriIndex = a(Mesh.GNDtriIndex);
    Index = 1:NumberOfRWG;
    Index(ObsoleteRWGs) = [];
    a = zeros(size(NumberOfRWG, 1), 1);
    a(Index) = 1:size(Mesh.RWG, 1);
    Index = find(ismember(Geom.RWGPortIndex, ObsoleteRWGs));
    Geom.RWGPortIndex(Index) = [];
    Geom.Ports(Index, :) = [];
    Geom.RWGPortIndex = a(Geom.RWGPortIndex);
    Mesh.r1 = PolygonNodes3D(Mesh.tri(:, 1), :);
    Mesh.r2 = PolygonNodes3D(Mesh.tri(:, 2), :);
    Mesh.r3 = PolygonNodes3D(Mesh.tri(:, 3), :);
    Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
    Geom.x = PolygonNodes3D(:, 1);
    Geom.y = PolygonNodes3D(:, 2);
    Geom.z = PolygonNodes3D(:, 3);
    Mesh.l(ObsoleteRWGs) = [];
    Mesh.rCommonEdge(ObsoleteRWGs, :) = [];
    Mesh.A(ObsoleteTriangles) = [];
    Mesh.Normal(ObsoleteTriangles, :) = [];

    % Geom.Polygons=Geom.Polygons;
    % Mesh.CellSize=Mesh.CellSize;
    % Geom.ResolutionBoundaryNodes=Geom.ResolutionBoundaryNodes;
    % Mesh.NumberOfTriPerPolygon=Mesh.NumberOfTriPerPolygon;
    % Mesh.NumberOfGNDTriPerPolygon=Mesh.NumberOfGNDTriPerPolygon;

    return
