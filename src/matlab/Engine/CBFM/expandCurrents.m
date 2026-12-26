function current = expandCurrents(basis, indices, coefficients, nRWG)
    % EXPANDCURRENTS Sum overlapping block contributions at each global edge.
    assert(numel(indices) == size(basis, 1), 'The RWG map and basis must have equal row counts.');
    scatter = sparse(indices(:), 1:numel(indices), 1, nRWG, numel(indices));
    current = scatter * (basis * coefficients);
end
