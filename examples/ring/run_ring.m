% Run from the extracted archive after CompileAll.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(here)));
spacing = 1.00;  % Ring radius in metres
[Z, folder, xy] = design_array('ring', spacing, true);
reference = compare_planar(folder);
Zfull = reference.Zfull;
save(fullfile(folder, 'comparison.mat'), 'xy', 'Z', 'Zfull');
disp(abs(Z(1:2:end, 1)));
