# From coordinates to impedance

Read the build instructions in [START_HERE](../START_HERE.md). Start MATLAB at the extracted root. For a first check, run check_release. CompileAll builds the native tools. Use a short writable path.

## Validate first and scale up

Run either driver from the root after CompileAll.

```matlab
[result, folder] = design_aperture('loops', 8);
[result, folder] = design_aperture('directors', 9);
```

The second argument is an integer lattice radius from 1 through 10. Loops occupy a square with 2r+1 sites per side. The circular array includes integer points satisfying x²+y² ≤ r². Edit a separate copy of aperture_geometry.m for other pitches, strip lengths or feed locations. Check clearance, electrical connections and port order after changes. Keep the centre of each feed on a shared mesh edge.

Both metal-only projects use 150 MHz, infinite PEC at z = 0, 40 mm strip width, 65 mm nominal mesh spacing and a CBF singular value cutoff of 1/25000. ACA is disabled. Geometry and feeds are in metres. The loops are horizontal at z = 0.50 with a 0.52 by 0.48 outer footprint. The 0.92 m driven strip and 0.84 and 0.78 m directors lie at z = 0.50, 0.84 and 1.18. Sites are referenced to the feed.

The driver first solves radius 1 at the selected pitch. It stops before the large solve if the relative impedance matrix difference from direct MoM reaches 0.1%. This is an example target. Set tolerances appropriate to the question. On the full array it checks that the Hermitian part of Z is positive semidefinite to roundoff and that the relative Frobenius difference between Z and its transpose is below 0.0001. Inspect output from failed runs as diagnostics only.

Each examples folder has a data.mat with smallZ and directZ (small test), Z (full reduced model), xy (metres) and voltage (volts). Compute accepted power in watts from 0.5 * real(voltage' * (Z \ voltage)) using peak phasors. See the worked drivers for plotting and use check_release for saved-data verification.

**Closely spaced loops.** Run `design_aperture('denseLoops', 8)` for the separately checked 0.80 m lattice. Rebuild with CompileAll first. All MATLAB solver paths now use reciprocal quadrature by default. The dense project also uses real basis vectors. Changing pitch alone does not select that basis. See [the full MoM and radiated-power tests](../validation/DENSE_LOOPS.md).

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

## Integration and additional layouts

The MATLAB drivers request reciprocal PEC integration by default. Near pairs use singularity extraction with three terms and 256 observation points against seven source points. The reactive part averages the two integration directions. The smooth radiation term and separated pairs use seven points on each triangle. OpenMoM uses several example-specific schedules. The two projects share the EFIE formulation and integration routines but their numerical settings need not match. Keep the environment variable OPENCBFM_QUADRATURE unset for normal solves. Its benchmark setting is for reproducing historical timings. Do not mix settings within a comparison.

- Run design_array('irregular',1,false) for a ring with azimuths 0, 54, 125, 181, 237 and 306 degrees. Compare with design_array('ring',1,false). Pass each returned folder to compare_planar.
- Run run_cbfm('SquarePlate',false,2) to halve the nominal spacing to 25 mm. Use 1 for 50 mm. The file plate_comparison.mat holds both complex current vectors on each of the two cuts. The original Jtrue and Japprox use a 20 nm transverse offset. For the figures and the paired-trace error see below.
- For a conducting airframe see the [mesh and validation procedure](../examples/aircraft/README.md). The geometry is generated in MATLAB. This example does not import arbitrary CAD files.

## Interactive fields

Open index.html locally in a browser. Pause stops the camera. Animate J shows the signed instantaneous component Re(Jᵢ exp(jφ)), with φ advancing by 45° per second for display. Choose x, y or z. Freeze holds the electrical phase and the slider covers 0° through 360°. Orange and blue represent opposite directions. The scale compresses absolute values logarithmically against the peak vector magnitude. The dark band includes values below the selected range. Magnitude returns to the time-independent phasor norm. Values are sampled at triangle centroids. The website stores the six real and imaginary component ratios to the local norm as signed bytes with step 1/127. Use the original solver data for numerical work.

Both station viewers open with odd ports 1 through 31 at 1 V and all other voltages zero for currents. The 2D and 3D pattern views open at broadside with all 768 odd ports at 1 V in phase and even ports at 0 V. Both use the same coupled solution at 170 MHz. Multiply I.Yant by the port voltage column and expand through the stored block basis to reproduce the current coefficients. The selector remembers the current drive separately from the pattern drive. Both pattern views share one drive. Cropping or rotating the camera does not change the pattern.

**2D cuts** show total transverse field cuts. For each direction u, sum A J exp(j k u·r) over triangle areas A, complex current vectors J and centroids r. Subtract the projection along u. For infinite PEC add reflected samples at (x,y,−z) with currents (−Jx,−Jy,Jz). Finite screens already contribute through their solved currents. Each trace uses 0.5° steps from −90° to +90° about +z in the xz and yz planes. Positive angles point toward +x and +y respectively. Normalize both cuts together to their largest sampled field, then apply 20 log10. This gives relative field, not absolute gain. The aircraft plot uses full MoM. The finite-image illustration repeats the central tile seven times in phase.

**RCS** shows total bistatic radar cross section for the 1 m square plate at 300 MHz, normal incidence, 1 V/m x polarization. Multiply the squared norm of the transverse sum by (kη)²/(4π |Einc|²), using η = 120π Ω, and convert square metres to dBsm. All cuts use centroid quadrature on the displayed meshes, with full-precision currents before display quantization. Treat deep nulls and narrow lobes as illustrative. The 2D cuts cover the upper hemisphere only. They are separate from the solver validation tables.

**Station cross-check.** At 2° intervals on both cuts, the displayed values for both drives agreed within 0.0005 dB with superposition of the 1,536 embedded element patterns referenced to 50 Ω. For voltage vector V and port impedance matrix Z, use incident voltage waves (V + 50 Z⁻¹V)/2. Sum each complex polarization before taking the vector norm. Both paths use the same solved model and centroid approximation. This checks indexing and excitation consistency, not physical accuracy.

### 3D patterns

Select **3D pattern** or **3D RCS**. The structure and pattern share the same camera. The aircraft opens with full spherical coverage. Choose Upper hemisphere to isolate the field above it. Other models show the upper hemisphere. Change Pattern size to adjust the visual radius independently of the physical geometry. Each radius is linear in dB above the displayed floor, with zero radius below the floor. Colour and radius use the peak over the sampled hemisphere, whereas 2D cuts use their own reference. The plate overlay shows relative RCS. Its 2D cuts give absolute dBsm. Single-port patterns include the response of the surrounding metal for the stated drive and terminations.

The surfaces use the same complex vector sum as the cuts, evaluated in both angles. Polar and azimuth steps are 0.5° and 2° for the station, 1° and 3° for the loops and director stacks, 1° and 2.5° for the full aircraft sphere, and 2° and 3° elsewhere. Display values are stored at 0.25 dB intervals. The aircraft uses full MoM. Semitransparent overlap keeps the geometry visible. The display scale and origin are graphical conventions.

### Plate interface samples

The x component along the y cut can jump across a horizontal triangle boundary. RWG functions enforce continuity of the component normal to the shared edge within the plane. They permit a jump in the tangential component. On the fine mesh at x = 20 nm, shifting y by 10 nm either side of −0.475 m gives normalized direct magnitudes of 10.95 and 3.35. Neither side alone represents the nodal value.

[plate_interface_trace.m](../Projects/SquarePlate/plate_interface_trace.m) evaluates four nearby points at each grid crossing (±20 nm along and ±10 nm across the cut). At the rim it uses only the interior limits. It averages the complex vectors before plotting |Jx|/|Hinc|. No solved coefficients change. The 50 mm and 25 mm traces contain 21 and 41 locations per line. Each error compares both complex vector cuts to direct MoM on that mesh using the relative Frobenius norm. This is a reduction check, not a mesh convergence estimate for a singular edge.

In [plate_meshes.mat](../validation/plate_meshes.mat), use plate.plate50 or plate.plate25. The fields traceAxis, traceDirect, traceReduced and traceError correspond to the displayed curves. Rows cover the x cut first and the y cut second. The one-sided Jtrue, Japprox and relative fields retain the original 41 samples per cut for both meshes. Their errors were 2.39% and 1.86% respectively.
