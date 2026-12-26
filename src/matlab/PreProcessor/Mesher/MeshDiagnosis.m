function MeshDiagnosis(Geom, Mesh)

    rCommonEdge = Mesh.rCommonEdge;
    x1 = Geom.x(Mesh.RWG(:, 1));
    y1 = Geom.y(Mesh.RWG(:, 1));
    z1 = Geom.z(Mesh.RWG(:, 1));
    x2 = Geom.x(Mesh.RWG(:, 3));
    y2 = Geom.y(Mesh.RWG(:, 3));
    z2 = Geom.z(Mesh.RWG(:, 3));
    Vector = [x2 y2 z2] - [x1 y1 z1];
    Norm = sqrt(Vector(:, 1).^2 + Vector(:, 2).^2 + Vector(:, 3).^2);
    Vector = [Vector(:, 1) ./ Norm Vector(:, 2) ./ Norm Vector(:, 3) ./ Norm];
    hold on;
    quiver3(rCommonEdge(:, 1), rCommonEdge(:, 2), rCommonEdge(:, 3), Vector(:, 1), ...
            Vector(:, 2), Vector(:, 3));
    text(Geom.x, Geom.y, Geom.z, num2str([1:size(Geom.x, 1)].'));
    text(Mesh.rc(:, 1), Mesh.rc(:, 2), Mesh.rc(:, 3), num2str([1:size(Mesh.rc, 1)].'));

    return
