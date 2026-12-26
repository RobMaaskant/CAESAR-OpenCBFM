% Compare a small copy with direct MoM before solving the full array.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(here)));
radius = 9;  % Number of lattice steps from the centre
[result, folder] = design_aperture('directors', radius);
figure('Color', 'w');
patch('Faces', result.triangles, 'Vertices', result.vertices, ...
      'FaceVertexCData', 20 * log10(max(result.amplitude / max(result.amplitude), 1e-6)), ...
      'FaceColor', 'flat', 'EdgeColor', 'none');
axis equal;
view(35, 40);
colormap(turbo);
clim([-40 0]);
colorbar;
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)');
title('Surface current magnitude in dB relative to peak');
disp(folder);
