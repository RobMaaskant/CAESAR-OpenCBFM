function Z = AssembleReducedMatrixLevel2(Const, useSymmetry, levelOne)
    % ASSEMBLEREDUCEDMATRIXLEVEL2 Project each distinct subarray interaction once.
    % Level two is defined only for the reciprocal finite-array branch.
    assert(useSymmetry, 'Level two requires reciprocal subarray interactions.');
    folder = fullfile(Const.ProjectPath, Const.OutputDirName, 'Temp');
    map = load(fullfile(folder, 'BlockAndPolygonData.mat'), ...
               'ZMoMSymmetryMatrixSubarrays', 'SubarrayDirectionMatrix');
    ids = map.ZMoMSymmetryMatrixSubarrays;
    directions = map.SubarrayDirectionMatrix;
    basis = load(fullfile(folder, 'CBFsSubarray.mat'), 'J_CBFs');
    B = basis.J_CBFs;
    rank = size(B, 2);
    Z = complex(zeros(size(ids, 1) * rank));
    for id = reshape(unique(ids(ids > 0)), 1, [])
        first = levelOneBlock(levelOne, folder, id);
        % Reaction testing uses a bilinear product even for complex bases.
        block = B.' * first * B;
        [row, col] = find(ids == id);
        reference = directions(row(1), col(1));
        for k = 1:numel(row)
            r = (row(k) - 1) * rank + (1:rank);
            c = (col(k) - 1) * rank + (1:rank);
            if directions(row(k), col(k)) == reference
                Z(r, c) = block;
            else
                Z(r, c) = block.';
            end
            if row(k) ~= col(k)
                Z(c, r) = Z(r, c).';
            end
        end
    end
end
