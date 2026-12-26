function plan = makeBlockPlan(symmetry, positions, types, basis, indices, k, minDistance, tol)
    % MAKEBLOCKPLAN Describe each distinct interaction once in MATLAB column order.
    % Pairs(:,n) holds observation ID, source ID, overlap and ACA flags for n.
    % Each translated block points to one shared basis and its own RWG map.

    [ids, first] = unique(symmetry(:), 'first');
    first = first(ids > 0);
    assert(isequal(ids(ids > 0), (1:numel(first))'), 'Nonconsecutive block IDs.');
    [row, col] = ind2sub(size(symmetry), first);
    delta = positions(row, :) - positions(col, :);
    distance = sqrt(sum(delta.^2, 2)) * k / (2 * pi);

    % Two blocks overlap exactly when their RWG incidence columns intersect.
    counts = cellfun(@numel, indices);
    owners = repelem((1:numel(indices))', counts(:));
    incidence = sparse(double(vertcat(indices{:})), owners, 1);
    shared = incidence.' * incidence;
    overlap = full(shared(first)) > 0;

    plan.Pairs = uint32([row col overlap distance >= minDistance].');
    plan.Type = uint32(types);
    plan.Indices = cellfun(@uint32, indices, 'UniformOutput', false);
    plan.Basis = basis;
    plan.Tolerance = double(tol);
    % Bound the largest page to about 32 MiB for typical block ranks.
    maxRank = max(cellfun(@(b) size(b, 2), basis));
    plan.PageSize = uint32(max(1, min(512, floor(2^21 / maxRank^2))));
end
