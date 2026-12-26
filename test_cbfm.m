function test_cbfm
    % TEST_CBFM Lightweight checks that require only MATLAB.
    root = fileparts(mfilename('fullpath'));
    previous = path;
    cleanup = onCleanup(@() path(previous));
    addpath(genpath(fullfile(root, 'src', 'matlab')), fullfile(root, 'Projects', 'LOFAR'));
    [B, s] = ReduceBasisFunctionSet(diag([1 0.1 0.009]), 100, false);
    assert(size(B, 2) == 2 && abs(s(3) - 0.009) < 1e-14);
    V.Transmit = [1; 2i];
    V.Receive = [];
    V.Yant = eye(2);
    Z = [2 + 1i 3; 3 4 - 2i];
    I = GaussianElimination(V, Z);
    assert(norm(Z * I.Transmit - V.Transmit) < 1e-12 && isempty(I.Receive));
    assert(norm(Z * I.Yant - eye(2)) < 1e-12);
    assert(isequal(expandCurrents(eye(3), [1; 2; 1], [1; 2; 3], 2), [4; 2]));
    [X, Y] = ComputeElementPositions_48Tiles(.15, 1.25, 5);
    assert(size(unique([X Y], 'rows'), 1) == 768);
    polygons = Read3DT(fullfile(root, 'Projects', 'HBA_CBFM', 'HBA_DualPolElement.3dt'));
    assert(isequal(size(polygons), [28 4]) && max(polygons(:, 4)) == 6);
    % Compact requests must preserve the first representative, including overlap.
    symmetry = [1 2 3; 0 1 2; 0 0 1];
    position = [0 0 0; 1 0 0; 2 0 0];
    edges = {[1; 2]; [2; 3]; [3; 4]};
    plan = makeBlockPlan(symmetry, position, [1; 1; 1], {[1; 1i]}, edges, 2 * pi, 1.5, 1000);
    expected = [1 1 1; 1 2 3; 1 1 0; 0 0 1];
    assert(isequal(plan.Pairs, uint32(expected)));
    assert(isequal(plan.Indices{2}, uint32([2; 3])));
    assert(plan.PageSize == 512);
    % Unequal ranks and a final self block exercise both transfer directions.
    plan.Basis = {eye(2), eye(3)};
    plan.Type = uint32([1; 2]);
    plan.Pairs = uint32([1 1 2; 1 2 2; 1 0 1; 0 0 0]);
    plan.BothPasses = true;
    [dims, slots] = blockBufferLayout(plan);
    assert(isequal(dims, [2 2 3 3; 2 3 3 2]) && isequal(slots, [1 2 3 5]));
    plan.BothPasses = false;
    [dims, slots] = blockBufferLayout(plan);
    assert(isequal(dims, [2 2 3; 2 3 3]) && isequal(slots, 1:3));
    % A complex reciprocal basis must also represent conjugate currents.
    B = [1 0; 1i 0; 0 1; 0 2];
    Q = realCurrentBasis(B);
    assert(isreal(Q) && size(Q, 2) == 3);
    assert(norm(Q.' * Q - eye(3), 'fro') < 1e-12);
    assert(norm(Q * (Q.' * conj(B)) - conj(B), 'fro') < 1e-12);
    Z = diag([2 1 4 5]) + 1i * ones(4);
    z = Q.' * Z * Q;
    assert(min(eig((z + z') / 2)) > 0 && norm(z - z.', 'fro') < 1e-12);
    fprintf('CBFM component checks passed.\n');
end
