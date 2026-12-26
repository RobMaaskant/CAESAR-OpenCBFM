function MappedRWGIndices = ...
    MappingOfRWGIndicesOnMesh(OriginalRWGIndices, rOffset, ALLRWGs, ALLNodes)

    Tol = 1e10;
    a = ALLNodes(ALLRWGs(OriginalRWGIndices, 1), :);
    b = ALLNodes(ALLRWGs(OriginalRWGIndices, 2), :);
    c = ALLNodes(ALLRWGs(OriginalRWGIndices, 3), :);
    d = ALLNodes(ALLRWGs(OriginalRWGIndices, 4), :);
    Min = min(a) + rOffset - 1 / Tol;
    % Find box where mapped RWGs are located (consider first point of RWG only)
    Max = max(a) + rOffset + 1 / Tol;
    r = [a b c d] + repmat(rOffset, size(a, 1), 4);

    rALL = ALLNodes(ALLRWGs(:, 1), :); % Consider all first points of all the RWGs
    % Index holding the RWGs that are within this block, map on this subset only
    Index = find(((rALL(:, 1) >= Min(1)) & (rALL(:, 1) <= Max(1))) & ((rALL(:, 2) >= Min(2)) & (rALL(:, ...
                                                                                                     2) <= Max(2))) & ((rALL(:, 3) >= Min(3)) & (rALL(:, 3) <= Max(3))));
    a = ALLNodes(ALLRWGs(Index, 1), :);
    b = ALLNodes(ALLRWGs(Index, 2), :);
    c = ALLNodes(ALLRWGs(Index, 3), :);
    d = ALLNodes(ALLRWGs(Index, 4), :);
    rALL = [a b c d]; % Matrix with coordinates of the RWGs within this block

    rALL = round(rALL * Tol) / Tol;
    r = round(r * Tol) / Tol;
    [rALLTemp, I1] = sortrows(rALL);
    rALL = rALL(I1, :);
    [rTemp, I2] = sortrows(r);
    r = r(I2, :);
    MappedRWGIndices = find(ismember(rALL, r, 'rows')); % Map RWGs on this relatively small subset
    MappedRWGIndices = I1(MappedRWGIndices);
    MappedRWGIndices(I2) = MappedRWGIndices;

    MappedRWGIndices = Index(MappedRWGIndices); % Find original RWG indices for entire structure

    return
