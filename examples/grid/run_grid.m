% Run from the extracted archive after CompileAll.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(here)));
spacing = 0.90;  % Grid pitch in metres
[Z, folder, xy] = design_array('grid', spacing, true);
reference = compare_planar(folder);
Zfull = reference.Zfull;
save(fullfile(folder, 'comparison.mat'), 'xy', 'Z', 'Zfull');
disp(abs(Z(1:2:end, 1)));
