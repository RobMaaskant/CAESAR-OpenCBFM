function report = check_lofar(input)
    % CHECK_LOFAR Test a new 170 MHz station solve or the archived result.
    %   With no arguments this uses the saved 1536-port impedance matrix.
    %   Supply the HBA48Tiles run folder to test a different station solution.
    base = fileparts(mfilename('fullpath'));
    if nargin == 0
        input = fullfile(base, 'lofar_Z.mat');
    end
    if isfolder(input)
        a = load(fullfile(input, 'EM_Output', 'EngineDataFreqNo1.mat'), 'Zant');
        Z = a.Zant;
    else
        a = load(input, 'Z');
        Z = a.Z;
    end
    assert(isequal(size(Z), [1536, 1536]));
    report = check_port_passivity(Z);
    assert(report.passive && report.sigma50 <= 1 + 1e-9);
    assert(report.reciprocity < 1e-5);
end
