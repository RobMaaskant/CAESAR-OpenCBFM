function results = verify_cbfm(names)
    % VERIFY_CBFM Run cases independently, reporting failures after the suite.
    if nargin == 0
        names = {'SquarePlate', 'HBA_CBFM', 'CBFMethod', 'MLCBFM', 'PerturbedInfArray', 'HBA48Tiles', 'TSA112'};
    end
    names = cellstr(string(names(:)));
    folder = strings(size(names));
    failure = strings(size(names));
    seconds = zeros(size(names));
    for k = 1:numel(names)
        start = tic;
        try
            folder(k) = run_cbfm(names{k}, false);
            if any(strcmpi(names{k}, {'TSA112', 'slots'}))
                a = load(fullfile(folder(k), 'TSA112-results.mat'));
                assert(isequal(size(a.S), [112 112]) && all(isfinite(a.S), 'all'));
                assert(a.covered == 78341 && a.portResidual < 1e-7);
                assert(a.reciprocity < 1e-5 && a.maxSingular <= 1 + 1e-6);
                assert(isequal(size(a.J), [53536 3]) && all(isfinite(a.J), 'all'));
            else
                output = fullfile(folder(k), 'EM_Output', 'EngineDataFreqNo1.mat');
                if any(strcmpi(names{k}, {'HBA48Tiles', 'lofar'}))
                    check_port_passivity(folder(k));
                end
                data = load(output, 'I');
                values = struct2cell(data.I);
                assert(any(~cellfun(@isempty, values)), 'No currents returned.');
                assert(all(cellfun(@(x) all(isfinite(x(:))), values)), 'Nonfinite currents.');
            end
        catch err
            failure(k) = string(err.message);
            fprintf(2, '%s\n', getReport(err, 'extended', 'hyperlinks', 'off'));
        end
        seconds(k) = toc(start);
    end
    results = table(names, seconds, folder, failure);
    disp(results);
    assert(all(failure == ""), 'At least one CBFM case failed.');
end
