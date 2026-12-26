function result = compare_aircraft(reference, reduced)
    % Compare only when the two independent calculations use the same mesh.
    assert(isequal(reference.nodes, reduced.nodes) && isequal(reference.tri, reduced.tri));
    assert(isequal(reference.section, reduced.section) && reference.frequencyMHz == reduced.frequencyMHz);
    result = reduced;
    result.exact = reference.exact;
    result.Zfull = reference.Zfull;
    result.residual = reference.residual;
    result.condFull = reference.condFull;
    result.fullSolve = reference.fullSolve;
    result.loadSeconds = reference.loadSeconds;
    result.assembly = reference.assembly;
    seam = reduced.seam;
    relative = @(x, y) norm(x - y) / norm(y);
    result.coefficientError = relative(reduced.coeff, reference.exact);
    result.seamError = relative(reduced.coeff(seam), reference.exact(seam));
    result.impedanceError = relative(reduced.Z, reference.Zfull);
    fprintf('Full %.7g %+.7gj ohm, reduced %.7g %+.7gj ohm\n', ...
            real(reference.Zfull), imag(reference.Zfull), real(reduced.Z), imag(reduced.Z));
    fprintf('Relative coefficient, interface and feed errors %.6g, %.6g, %.6g\n', ...
            result.coefficientError, result.seamError, result.impedanceError);
    fprintf('ACA sampled %d of %d entries across %d separated pairs\n', ...
            reduced.samples, reduced.possible, reduced.compressed);
end
