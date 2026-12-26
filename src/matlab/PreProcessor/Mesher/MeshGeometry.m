function [Mesh, Geom, varargout] = MeshGeometry(Mesh, Geom, Const)

    Polygons = Geom.Polygons;
    ResBoundaryNodes = Geom.ResolutionBoundaryNodes;
    CellSize = Mesh.CellSize;

    RotationMatrices = ComputeRotationMatrices(Polygons);

    BoundaryNodes3D = GenerateAllPolygonBoundaryNodes(Polygons, ResBoundaryNodes);
    InternalNodes3D = GenerateAllPolygonInternalNodes(Polygons, CellSize, RotationMatrices);
    ConnectionNodes3D = GenerateAllPolygonConnectionNodes(Polygons, BoundaryNodes3D, RotationMatrices);

    PolygonNodes3D = [ConnectionNodes3D; InternalNodes3D; BoundaryNodes3D];
    PolygonNodes3D = RemoveCoincidingNodesPerPolygon(PolygonNodes3D);

    [Tri, PolygonNodes3D] = Mesh3DPolygons(Polygons, PolygonNodes3D, RotationMatrices);
    PolygonNodes3D = IterativeMeshEqualization(Tri, PolygonNodes3D, BoundaryNodes3D, 3);

    if Const.InfGndPlane == true
        [FlippedNodes3D, FlippedTri] = GenerateGNDConnectionTriangles(Tri, PolygonNodes3D);
        PolygonNodes3D = [PolygonNodes3D(:, 1:3); FlippedNodes3D];
        Tri = [Tri; FlippedTri];
    end

    Geom.x = PolygonNodes3D(:, 1);
    Geom.y = PolygonNodes3D(:, 2);
    Geom.z = PolygonNodes3D(:, 3);

    Mesh.r1 = [Geom.x(Tri(:, 1)) Geom.y(Tri(:, 1)) Geom.z(Tri(:, 1))];
    Mesh.r2 = [Geom.x(Tri(:, 2)) Geom.y(Tri(:, 2)) Geom.z(Tri(:, 2))];
    Mesh.r3 = [Geom.x(Tri(:, 3)) Geom.y(Tri(:, 3)) Geom.z(Tri(:, 3))];
    Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
    [Mesh.A, Mesh.Normal] = AreaNormalTriangle(Mesh.r1, Mesh.r2, Mesh.r3);

    if Const.InfGndPlane
        Mesh.GNDtriIndex = find(Mesh.rc(:, 3) < 1e-10);
    else
        Mesh.GNDtriIndex = [];
    end

    Mesh.tri = Tri;

    if nargout == 3
        varargout = {BoundaryNodes3D};
    end

    return
