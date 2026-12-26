function Z = tsa112Reduced(Const, plan, positions, ids)
    % TSA112REDUCED Galerkin projection with all interactions kept in RAM.
    % Process equal displacements together to reuse the ordered PEC integrals.
    work = fullfile(Const.ProjectPath, Const.OutputDirName, 'Temp');
    d = load(fullfile(work, 'BlockAndPolygonData.mat'), 'DirectionMatrix');
    rank = cellfun(@(v) size(v, 2), plan.Basis);
    ends = cumsum([0 reshape(rank(plan.Type), 1, [])]);
    Z = complex(zeros(ends(end)));
    first = double(plan.Pairs(1:2, :)).';
    offsets = positions(first(:, 1), :) - positions(first(:, 2), :);
    [~, order] = sortrows(offsets);
    count = numel(order);
    for j = 1:count
        n = order(j);
        a = first(n, 1); b = first(n, 2);
        test = plan.Basis{plan.Type(a)};
        source = plan.Basis{plan.Type(b)};
        tile = tsa112Matrix(Const, plan.Indices{a}, plan.Indices{b});
        value = (test.' * tile) * source;
        [rr, cc] = find(ids == n);
        for p = 1:numel(rr)
            r = rr(p); c = cc(p);
            ii = ends(r) + 1:ends(r + 1);
            jj = ends(c) + 1:ends(c + 1);
            if d.DirectionMatrix(r, c) == d.DirectionMatrix(a, b)
                Z(ii, jj) = value;
            else
                Z(ii, jj) = value.';
            end
            if r ~= c, Z(jj, ii) = Z(ii, jj).'; end
        end
        if mod(j, 100) == 0 || j == count
            Display(Const, sprintf('Reduced interactions %d/%d', j, count));
        end
    end
    tsa112Matrix();
end
