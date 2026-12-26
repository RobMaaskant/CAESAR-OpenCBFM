% Run after CompileAll. Keep the 1 m radius and polarization fixed.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(here)));
for layout = {'ring', 'irregular'}
    start = tic;
    [Z, folder, xy] = design_array(layout{1}, 1, false);
    seconds = toc(start);
    [i, j] = ndgrid(1:size(xy, 1));
    offsets = unique(round(xy(i(:), :) - xy(j(:), :), 10), 'rows');
    reference = compare_planar(folder);
    Zfull = reference.Zfull;
    fprintf('%s, %d distinct signed offsets, %.2f s before direct MoM\n', ...
            layout{1}, size(offsets, 1), seconds);
    save(fullfile(folder, 'comparison.mat'), 'xy', 'Z', 'Zfull', 'seconds');
    disp(abs(Z(1:2:end, 1)));
end
