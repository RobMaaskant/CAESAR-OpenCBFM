function BuildSizeMatrixZBlockReduced(Const)
    % BUILDSIZEMATRIXZBLOCKREDUCED Expand representative sizes to the whole array.
    % The third plane indicates whether a block has its representative's orientation.
    file = fullfile(Const.ProjectPath, Const.OutputDirName, 'Temp', 'BlockAndPolygonData.mat');
    data = load(file, 'ZMoMSymmetryMatrix', 'SizeListZBlockReduced', 'DirectionMatrix');
    ids = data.ZMoMSymmetryMatrix;
    active = find(ids);
    [index, first] = unique(ids(active), 'first');
    assert(isequal(index(:), (1:numel(first))'), 'Invalid interaction numbering.');
    signs = data.DirectionMatrix(active(first));
    same = data.DirectionMatrix(active) == signs(ids(active));
    sizes = data.SizeListZBlockReduced(ids(active), :);
    sizes(~same, :) = sizes(~same, [2 1]);

    flat = zeros(numel(ids), 3);
    flat(active, :) = [sizes same(:)];
    SizeMatrixZBlockReduced = reshape(flat, [size(ids), 3]);
    save(file, 'SizeMatrixZBlockReduced', '-append');
end
