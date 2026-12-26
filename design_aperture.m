function [result, folder] = design_aperture(kind, radius)
    % DESIGN_APERTURE Validate a small copy before solving a finite aperture.
    %   design_aperture('loops', 8) gives 17 by 17 rectangular loops.
    %   design_aperture('denseLoops', 8) uses 0.80 m pitch and reciprocal quadrature.
    %   design_aperture('directors', 9) gives 253 driven sites.
    [~, xy] = aperture_geometry(kind, radius);
    small = run_cbfm('HBA_CBFM', false, struct('kind', kind, 'radius', 1));
    direct = compare_planar(small);
    assert(direct.error < 1e-3, 'Small-array impedance error exceeds the 0.1 percent design target.');
    sample = load(fullfile(small, 'EM_Output', 'EngineDataFreqNo1.mat'), 'Zant');
    result.smallZ = sample.Zant;
    result.directZ = direct.Zfull;
    result.error = direct.error;
    result.maxOhm = direct.maxOhm;

    folder = run_cbfm('HBA_CBFM', false, struct('kind', kind, 'radius', radius));
    d = load(fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat'), ...
             'Const', 'Geom', 'Mesh', 'I', 'CBFM', 'Zant');
    Z = d.Zant;
    assert(isequal(size(Z), [1 1] * size(xy, 1)));
    assert(max(abs(d.Geom.Ports(:, 1:2) - xy), [], 'all') < 1e-7);
    physics = check_port_passivity(Z);
    result.minimumOhm = min(physics.eigenvalues_ohm);
    result.reciprocity = physics.reciprocity;
    result.Z = Z;
    result.xy = xy;
    result.rwg = size(d.Mesh.RWG, 1);
    result.modes = size(d.I.Transmit, 1);

    % Real Gaussian taper with 1 V at the centre. Combine unit-voltage solutions.
    voltage = exp(-3 * sum(xy.^2, 2) / max(abs(xy), [], 'all')^2);
    result.voltage = voltage;
    root = fileparts(mfilename('fullpath'));
    original = pwd;
    oldPath = path;
    cleanup = onCleanup(@() restore(original, oldPath));
    addpath(genpath(fullfile(root, 'src', 'matlab')));
    d.Const.ProjectPath = folder;
    d.CBFM.ExcitationField.Vin = voltage.';
    d.I.Transmit = d.I.Transmit * voltage;
    J = GetCurCentroids(d.Geom, d.Mesh, d.Const, d.I, d.CBFM, false, 1);
    result.vertices = [d.Geom.x d.Geom.y d.Geom.z];
    result.triangles = d.Mesh.tri;
    result.amplitude = vecnorm(J.Transmit(:, :, 1), 2, 2);
    assert(numel(result.amplitude) == size(result.triangles, 1));
    assert(all(isfinite(result.amplitude)) && max(result.amplitude) > 0);
    save(fullfile(folder, 'aperture.mat'), 'result');
    fprintf('Reciprocity %.6g, minimum %.6g ohm\n', result.reciprocity, result.minimumOhm);
    assert(physics.passive && physics.reciprocity < 1e-4);
end

function restore(original, oldPath)
    cd(original);
    path(oldPath);
end
