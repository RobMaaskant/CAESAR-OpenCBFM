function I = GaussianElimination(V, Z)
    % GAUSSIANELIMINATION Solve all available excitation families together.
    names = intersect({'Transmit', 'Receive', 'Yant'}, fieldnames(V), 'stable');
    I = struct();
    rhs = cell(size(names));
    width = zeros(size(names));
    for k = 1:numel(names)
        block = V.(names{k});
        if isempty(block)
            block = zeros(size(Z, 1), 0);
        end
        assert(size(block, 1) == size(Z, 1), 'Unexpected %s excitation size.', names{k});
        rhs{k} = block;
        width(k) = size(block, 2);
    end
    assert(any(width), 'No excitations to solve.');
    solution = Z \ horzcat(rhs{:});
    offset = 0;
    for k = 1:numel(names)
        I.(names{k}) = solution(:, offset + (1:width(k)));
        offset = offset + width(k);
    end
end
