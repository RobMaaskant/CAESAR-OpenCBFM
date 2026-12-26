function Z = AssembleReducedMatrix(Const, useSymmetry, subarrayNo, blocks)
    % ASSEMBLEREDUCEDMATRIX Place each distinct interaction at all translated positions.
    % A reversed reciprocal interaction uses the ordinary transpose, never the adjoint.

    if nargin < 4, blocks = {}; end
    work = fullfile(Const.ProjectPath, Const.OutputDirName, 'Temp');
    data = load(fullfile(work, 'BlockAndPolygonData.mat'), 'ZMoMSymmetryMatrix', ...
                'SizeMatrixZBlockReduced', 'PageSize', 'ZMoMSymmetryMatrixSubarrays', 'NoOfSubarrays');
    if subarrayNo == 1
        Display(Const, 'Assembling the reduced matrix...');
    end

    % One representative pair suffices even when several subarrays are equivalent.
    [r, c] = find(data.ZMoMSymmetryMatrixSubarrays == subarrayNo, 1);
    assert(~isempty(r), 'Unknown subarray interaction.');
    self = r == c;
    n = size(data.ZMoMSymmetryMatrix, 1) / data.NoOfSubarrays;
    rows = (r - 1) * n + (1:n);
    cols = (c - 1) * n + (1:n);
    ids = data.ZMoMSymmetryMatrix(rows, cols);
    sizes = data.SizeMatrixZBlockReduced(rows, cols, :);

    % The last block column and first block row contain complete size lists.
    dim = sum(sizes(:, end, 1));
    Z = complex(zeros(dim, dim));
    rowStart = 1 + [zeros(1, n); cumsum(sizes(1:end - 1, :, 1), 1)];
    colStart = 1 + [0 cumsum(sizes(1, 1:end - 1, 2), 2)];

    % Pre-group occupied positions once. Ascending IDs keep a single page in memory.
    positions = find(ids);
    [distinct, ~, group] = unique(ids(positions));
    byBlock = accumarray(group(:), positions(:), [], @(p) {p});
    page = 0;
    for k = 1:numel(distinct)
        next = ceil(distinct(k) / data.PageSize);
        if isempty(blocks) && page ~= next
            page = next;
            upper = load(fullfile(work, sprintf('Upper%d.mat', page)), 'Blocks');
            if self && ~useSymmetry
                lower = load(fullfile(work, sprintf('Lower%d.mat', page)), 'Blocks');
            end
        end
        slot = mod(distinct(k) - 1, data.PageSize) + 1;
        if isempty(blocks)
            block = upper.Blocks{slot};
        else
            block = blocks{distinct(k)};
        end
        [row, col] = ind2sub(size(ids), byBlock{k});
        for p = 1:numel(row)
            i = row(p);
            j = col(p);
            ii = rowStart(i, j) + (0:sizes(i, j, 1) - 1);
            jj = colStart(j) + (0:sizes(i, j, 2) - 1);
            if sizes(i, j, 3)
                Z(ii, jj) = block;
            else
                Z(ii, jj) = block.';
            end
            if self && i ~= j
                if useSymmetry
                    Z(jj, ii) = Z(ii, jj).';
                else
                    if isempty(blocks)
                        reverse = lower.Blocks{slot};
                    else
                        reverse = blocks{distinct(k), 2};
                    end
                    if sizes(i, j, 3)
                        Z(jj, ii) = reverse;
                    else
                        Z(jj, ii) = reverse.';
                    end
                end
            end
        end
    end
end
