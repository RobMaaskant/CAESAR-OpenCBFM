function Q = realCurrentBasis(B)
    % REALCURRENTBASIS Preserve the selected currents and their complex conjugates.
    %   With real basis vectors the reciprocal reaction projection Q.'*Z*Q also
    %   preserves the power form Q'*Z*Q. Keep independent directions from both
    %   parts of each retained current. No additional physical cutoff is applied.
    validateattributes(B, {'double'}, {'2d', 'nonempty', 'finite'});
    [U, S, ~] = svd(full([real(B), imag(B)]), 'econ');
    values = diag(S);
    keep = values > max(size(B, 1), 2 * size(B, 2)) * eps(values(1));
    Q = U(:, keep);
    assert(~isempty(Q) && norm(B - Q * (Q.' * B), 'fro') <= 1e-10 * norm(B, 'fro'), ...
           'The real basis does not span the retained complex currents.');
end
