function ZIBC = BuildGramMatrix(Geom, Mesh)

    NoOfRWGs = size(Mesh.RWG, 1);
    NoOfTri = size(Mesh.tri, 1);

    TriCornerVertices = [Mesh.r1 Mesh.r2 Mesh.r3];
    Temp = zeros(NoOfTri, 3, 3);
    for m = 1:3
        for n = 1:3
            rm = TriCornerVertices(:, (m * 3 - 2):m * 3);
            rn = TriCornerVertices(:, (n * 3 - 2):n * 3);
            Temp(:, m, n) = (9 * sum(Mesh.rc .* Mesh.rc, 2) ...
                             - sum(Mesh.r1 .* Mesh.r2, 2) ...
                             - sum(Mesh.r1 .* Mesh.r3, 2) ...
                             - sum(Mesh.r2 .* Mesh.r3, 2) ...
                             - 6 * sum(rm .* Mesh.rc, 2) ...
                             - 6 * sum(rn .* Mesh.rc, 2) ...
                             + 6 * sum(rm .* rn, 2)) ./ (24 * Mesh.A);
        end
    end

    ZIBC = sparse(NoOfRWGs, NoOfRWGs);
    RWGtriList = Mesh.RWG(:, [5 6]);
    for RWGn = 1:NoOfRWGs
        TplusSourceRWG = RWGtriList(RWGn, 1);
        % find RWGs that overlap with Tplus triangle of the source RWG
        [Index1, Index2] = find(TplusSourceRWG == RWGtriList);
        rn = find(Mesh.RWG(RWGn, 1) == Mesh.tri(Mesh.RWG(RWGn, 5), :));
        for m = 1:length(Index1)
            RWGm = Index1(m);
            if Index2(m) == 1 % Tminus overlaps with Tplus? then - sign should be chosen
                rm = find(Mesh.RWG(RWGm, 1) == Mesh.tri(TplusSourceRWG, :));
                ZIBC(RWGm, RWGn) = ZIBC(RWGm, RWGn) + Mesh.l(RWGm) * Mesh.l(RWGn) * Temp(TplusSourceRWG, ...
                                                                                         rm, rn);
            else
                rm = find(Mesh.RWG(RWGm, 3) == Mesh.tri(TplusSourceRWG, :));
                ZIBC(RWGm, RWGn) = ZIBC(RWGm, RWGn) - Mesh.l(RWGm) * Mesh.l(RWGn) * Temp(TplusSourceRWG, ...
                                                                                         rm, rn);
            end
        end
        TminusSourceRWG = RWGtriList(RWGn, 2);
        % find RWGs that overlap with Tminus triangle of the source RWG
        [Index1, Index2] = find(TminusSourceRWG == RWGtriList);
        rn = find(Mesh.RWG(RWGn, 3) == Mesh.tri(Mesh.RWG(RWGn, 6), :));
        for m = 1:length(Index1)
            RWGm = Index1(m);
            if Index2(m) == 1 % Tminus overlaps with Tplus? then - sign should be chosen
                rm = find(Mesh.RWG(RWGm, 1) == Mesh.tri(TminusSourceRWG, :));
                ZIBC(RWGm, RWGn) = ZIBC(RWGm, RWGn) - Mesh.l(RWGm) * Mesh.l(RWGn) * ...
                    Temp(TminusSourceRWG, rm, rn);
            else
                rm = find(Mesh.RWG(RWGm, 3) == Mesh.tri(TminusSourceRWG, :));
                ZIBC(RWGm, RWGn) = ZIBC(RWGm, RWGn) + Mesh.l(RWGm) * Mesh.l(RWGn) * ...
                    Temp(TminusSourceRWG, rm, rn);
            end
        end

    end

    return
