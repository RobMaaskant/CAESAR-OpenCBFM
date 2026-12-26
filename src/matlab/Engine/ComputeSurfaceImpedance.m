function Zs = ComputeSurfaceImpedance(Const, Mesh, FreqCount)

    Freq = Const.Freq(FreqCount);

    if ~isempty(Const.MetalProperties) % If material is not defined then a PEC sheet is used
        Sigma = Const.MetalProperties(1);
        d = Const.MetalProperties(2);
        Mu = Const.Mu;
        Delta = sqrt(2 / (2 * pi * Freq * Mu * Sigma));
        Zs = (1 - j) / (2 * Sigma * Delta * tan((1 - j) * d / (2 * Delta))) * ones(size(Mesh.tri, 1), 1);
        Zs(Mesh.GNDtriIndex) = 0;
    else
        Zs = zeros(size(Mesh.tri, 1), 1);
    end

    if Const.CBFMethod
        Zs = zeros(size(Mesh.tri, 1), 1); % CBFMethod has not been extended yet for lossy metals
    end

    return
