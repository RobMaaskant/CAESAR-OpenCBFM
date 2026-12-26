function RunPostProcessor(Const)
    % RUNPOSTPROCESSOR Draw requested observables from completed frequencies.
    if ~Const.RunPostProcessor
        return
    end
    for k = 1:numel(Const.Freq)
        file = fullfile(Const.ProjectPath, Const.OutputDirName, sprintf('EngineDataFreqNo%d.mat', k));
        if Const.PlotPatterns && ismember(Const.Freq(k), Const.FreqVoltageGainPatterns)
            if ismember('FieldV', who('-file', file))
                result = load(file, 'FieldV');
                PlotVoltageGainPatterns(result.FieldV, Const, k);
            end
        end
        if Const.ShowCurrents && ismember(Const.Freq(k), Const.FreqCurrentPlots)
            d = load(file, 'Geom', 'Mesh', 'I', 'CBFM', 'Array');
            J = GetCurCentroids(d.Geom, d.Mesh, Const, d.I, d.CBFM, d.Array.MLCBFM, k);
            PlotAverageSurfaceCurrent(J, d.Geom, d.Mesh, Const, d.Array, 1, [], [], 1, [], [], k);
        end
        if Const.PlotImpedances && ismember('Zant', who('-file', file))
            result = load(file, 'Zant');
            Zantenna(:, :, k) = result.Zant; %#ok<AGROW>
        end
    end
    if Const.PlotImpedances && exist('Zantenna', 'var')
        PlotImpedances(Const, Zantenna);
    end
end
