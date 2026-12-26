# From coordinates to impedance

Read the build instructions in [START_HERE](../START_HERE.md). Start MATLAB at the extracted root. For a first check, run check_release. CompileAll builds the native tools. Use a short writable path.

## Choose a template

| Need | Start with | What to keep |
|---|---|---|
| A new planar layout | design_array.m and Projects/HBA_CBFM/EM_Main.m | Fixed crossed dipoles, feed pairs, infinite PEC plane, 150 MHz |
| A small reference line | first_array(7) | The supplied direct solution applies to that geometry only |
| A connected tapered slot aperture | Projects/EMBRACE | Check junction edges, block overlap and gap feeds |
| Finite screens | Projects/LOFAR | Keep screen currents and feeds distinct. Check convergence on a smaller tile first |
| Plane-wave scattering | Projects/SquarePlate | Preserve incident polarization and cut conventions |

Only the first row takes arbitrary x,y coordinates through this interface. Other geometries require a separate implementation based on the relevant project. Use PEC surfaces only. The solver has no dielectric or multilayer model.

## Create a driver

Create my_projects/L_array/run_L.m with this starting point. Run it from the extracted root with run('my_projects/L_array/run_L.m'). The driver locates the toolbox relative to itself.

```matlab
here = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(here)));
pitch = 0.90;  % metres
xy = pitch * [0 0; 1 0; 2 0; 0 1; 0 2];
[Z, folder, sites] = design_array(xy, [], true);
reference = compare_planar(folder);
save(fullfile(here, 'results.mat'), 'Z', 'sites', 'reference');
```

- Supply a finite real double matrix, one row per site in metres. Use at least two sites. Each pair must differ by more than 0.732 m along x or y for the conservative footprint check. Avoid touching conductors. All sites have the same height and orientation. For a ring the elements remain parallel.
- Keep the second argument empty for coordinates. Named alternatives are design_array('grid',0.90) with the centre first and design_array('ring',1.0) with the positive x site first. The ring argument is radius in metres. The final logical flag controls figures.
- Z is the complex 2N × 2N open-circuit impedance matrix in ohms. Site k owns ports 2k−1 and 2k. Compare abs(Z(3,1)) with abs(Z(4,2)) for the first two sites. With the example order the tips are sites 3 and 5. The first voltage excitation sets port 1 to 1 V and all other voltages to zero. Its current map represents a different boundary condition from an open-circuit Z column.
- folder points to the isolated run. EM_Output/EngineDataFreqNo1.mat contains Zant, mesh, geometry and currents. Preserve the run until comparisons complete.

## Decide how much to trust a result

compare_planar is for 2–12 of these identical translated elements. It assembles the dense unreduced EFIE on the same mesh and reuses equal offsets. Report norm(Z−Zfull,'fro') / norm(Zfull,'fro') and the largest entrywise difference in ohms. This isolates basis reduction error. Both calculations share a kernel, mesh and feed model. Refine the mesh separately and check reciprocity, power and basis sensitivity before design decisions. Dense memory scales quadratically with unknown count. Larger arrays need estimates and a smaller direct check.

The grid and ring projects contain computed matrices and scripts. The five-site L above gave a 0.00108% relative difference from direct MoM (maximum 0.00335 Ω). Inspect coordinates and port order after every change.
