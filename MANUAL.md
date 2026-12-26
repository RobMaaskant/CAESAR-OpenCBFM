# CAESAR OpenCBFM · Solver manual

OpenCBFM is a MATLAB electromagnetic solver for conducting structures and antenna arrays. It combines the characteristic basis function method with the OpenMoM electric field integral equation kernel. Seven examples come with saved results and a [23-page guide](docs/OpenCBFM-EM-Guide.pdf).

## First simulation

Follow [the worked dipole example](START_HERE.md) for a complete driver, the expected plot, a guide to EM_Main.m and a pitch-change exercise. See [first_array.m](first_array.m) for the runnable comparison.

## Inspect the saved results

Open the extracted OpenCBFM folder in MATLAB. These commands use the [validation data](validation/README.txt) without compiling or launching a simulation.

~~~matlab
cd validation
check_validation
check_tsa112       % current map and coupling at the voltage gaps
check_vivaldi      % angular field error for the two-level reduction
cd ..
~~~

## Surface currents in 3D

Open **docs/index.html** from the extracted directory. The first model shows the 48-tile station at 170 MHz with two steps of magnification. Use Fit to see the entire station. Zoom keeps the current rotation state. Dragging, tapping on a touchscreen or using the arrow keys pauses rotation. Use Rotate to restart it. For new layouts see [the design interface](docs/API.md). Under Templates, select **Vivaldi tiles** or **Two levels** to switch between the two 1 GHz solutions. The seven-tile view opens first. Select **Mesh** to inspect the triangles.

The viewer uses the magnitude of the complex three-component surface current density at each triangle centroid, in A/m. It evaluates the norm as the square root of the sum of the three squared component magnitudes. Each triangle has one value. Colour shows 20 log₁₀(|J| / peak) with one peak across the entire model, including when zoomed into one tile. Changing the colour range clips the display at its lower limit without changing the sampled value. The readout shows the selected triangle's magnitude and relative level. It does not show phase or direction.

| Example | Excitation shown | Peak current density (A/m) |
|---|---|---:|
| Radio telescope | First polarization of all 16 sites in tile 1 at 1 V, ports 1, 3, …, 31 | 1.6256 |
| Single-level Vivaldi | First unit voltage drive of 21 | 7.9140 |
| Two-level Vivaldi | First unit voltage drive of 21 | 7.9154 |
| Finite images | First of three drives on the centre tile, repeated at broadside | 7.9630 |
| Dipole line | First unit voltage drive of 22 | 1.4167 |
| Square plate | Plane wave, reduced solution | 0.02320 |
| Connected slots | Slot 29 with the remaining feeds matched to 50 Ω | 10.6053 |

**Station geometry.** All 16 sites in each tile share one conducting 5 × 5 m screen. There are 48 separate screens and 15 cm gaps between adjacent tiles. The mesh contains 281,856 ground triangles with 1,200 m² of total area and 960 m of exterior boundary. No internal slot edges were found. The one-element view crops the screen for inspection. Selecting another tile changes only the view, leaving the excitation on tile 1.

The station current map includes the dipoles and finite ground screens. Pause rotation and point at a triangle for a reading. For models with an ideal infinite ground plane, the plane itself is implicit.

**Numerical source.** The reconstruction uses GetCurCentroids and the same drive, ground exclusion and basis expansion as [the MATLAB figure exporter](export_cbfm_figures.m). The connected-slot model uses J from TSA112-results.mat. The station retains all 539,904 triangle samples with nine mesh templates and separate magnitudes per site. The finite-image example repeats the 1,422-face tile at the specified offsets. The web data stores magnitudes in single precision and rounds coordinates to 0.1 micrometres. For new input parameters, run the solver and use its outputs for analysis. The website displays the supplied runs.

## Build and run

The tested configuration is 64-bit Windows, MATLAB R2026b Update 1 and the MATLAB MinGW-w64 C/C++ compiler add-on. Use a writable local folder. Install the add-on and select MinGW-w64 with `mex -setup C++` if needed. From the OpenCBFM folder, run

~~~matlab
CompileAll
test_cbfm
[Z, folder] = first_array(7);
~~~

Each example writes its results under `runs/`. The second argument controls interactive plots. Pass `false` for batch use. The full station needs considerably more time and memory than the smaller examples. Calling `verify_cbfm` or `export_cbfm_figures` with no arguments launches all seven simulations.

| Case | Name | MHz | Guide pages |
|---|---|---:|---|
| 1 | SquarePlate | 300 | 8 |
| 2 | HBA_CBFM | 150 | 9–10 |
| 3 | CBFMethod | 1000 | 11 |
| 4 | MLCBFM | 1000 | 12 |
| 5 | PerturbedInfArray | 1000 | 13 |
| 6 | HBA48Tiles | 170 | 14–15 |
| 7 | TSA112 | 1000 | 16–19 |

The LOFAR and EMBRACE examples build on doctoral research conducted at ASTRON, the Netherlands Institute for Radio Astronomy.

## LOFAR at 170 MHz

The 48-tile example uses finite ground screens, 1,536 ports and 10,752 real basis directions. After truncation of the local singular vectors, `CBFM.RealBasis` retains independent real and imaginary directions. For these directions the reciprocal projection also preserves the Hermitian power form of the underlying operator. The inverse ACA tolerance is 1e6. No eigenvalues were clipped.

For the saved station, the minimum eigenvalue of the Hermitian part of Z is 60.134 ohms and the largest scattering singular value at 50 ohms is 0.90628. This confirms port passivity at the simulated frequency. See [the basis study](validation/LOFAR-convergence.csv) and pages 21–22 for sensitivity to basis size. Relative to 19,200 modes, the default differs by 4.74% in the full matrix, 1.95% in the driven current vector and 0.556% in accepted power. The last enrichment still changes Z by 2.05%. Treat this example as a passive reduced model with measurable basis sensitivity. A full MoM solution of the station is unavailable.

Use `check_port_passivity(folder)` after a new solve. Calling it without an output raises an error on negative power. Request its output to inspect the least passive excitation. The ordinary station command can resume a compatible unfinished run.

## Matrix storage and timing

By default, dense PEC blocks pass directly into MATLAB memory through pecTile. The Windows worker transfers reduced blocks in shared memory, including independent forward and reverse blocks for scanned arrays. The two-level solver also keeps first-level matrices in memory when the budget permits. Each auxiliary buffer has a budget of one quarter of available memory, capped at 1 GiB. The transfer estimate allows five times the raw payload for staging. The budget excludes the full solve.

Automatic mode falls back to files for oversized transfers or unavailable shared memory. The `files` setting selects file transfer for cases 1–6. The `ram` setting bypasses the auxiliary budget for controlled tests. The shared transfer still has a 2 GiB limit. TSA112 uses its own cache. Lossy blocks and image sums use the original worker. Mesh data, input plans, basis functions, checkpoints and final results still use files. Windows can page memory to disk.

~~~matlab
setenv('OPENCBFM_MATRIX_STORAGE','auto');
runs = benchmark_cbfm('HBA_CBFM', 3);
~~~

Compile first. Each trial times a full call to run_cbfm. Use repeated trials to estimate the median and range on your computer.

**Seven simulations passed in 56 min 42 s on 26 December 2026.**

Dell Pro 14 Plus PB14250 · Intel Core Ultra 7 255U (12 cores, 14 logical processors) · 32 GB RAM<br>
Windows 11 Education x64 (build 26300) · MATLAB R2026b Update 1 · MinGW-w64

Each case ran once in a new folder with figures disabled and automatic matrix storage. The station started without checkpoints. The total uses unrounded times and excludes compilation and post-run checks. System load was uncontrolled. See page 23 of the guide, the [per-case results](validation/reproduction/README.md) and the [validation summary](docs/OpenCBFM-Validation.pdf).

## Interconnected tapered-slot array

This example builds on doctoral research at ASTRON, the Netherlands Institute for Radio Astronomy. The array layout and choice of plots follow Fig. 9 of *Analysis of Large Microstrip-Fed Tapered Slot Antenna Arrays by Combining Electrodynamic and Quasi-Static Field Models*. The mesh is a new construction. The ports are located directly across the slots. Connector-plane measurements in the paper include a different feed system.

### Inspect the array and check the solution

1. Extract the complete directory. Use 64-bit MATLAB with the MATLAB Support for MinGW-w64 C/C++ Compiler add-on. The verification environment used R2026b.
2. Open CompileAll.m in the root directory and click Run. It builds the standalone workers and the in-memory PEC interface from source. Use the same MATLAB installation for compilation and simulation.
3. In the root directory, run the following MATLAB commands.

```matlab
addpath(fullfile(pwd,'Projects','EMBRACE'))
folder = TSA112(false,true);  % topology checks only
checkTSA112(folder);          % compare two translated crosses with direct integration
folder = run_cbfm('TSA112');        % full calculation and plots
[pGap,pRad] = checkTSA112Power(folder);  % optional power check
```

Use TSA112(false) to suppress the plots. Each run creates a new directory below runs/EMBRACE/TSA112. Run showTSA112 to open the latest current and scattering figures immediately. Use showTSA112(folder) to select a specific run. The portable TSA112-results.mat file contains S, Z, complex centroid currents J, the triangle connectivity tri, coordinates xyz in metres, port positions, the loaded terminal currents and voltages, and numerical checks.

### Excitation and geometry

At 1 GHz, the 56 x-oriented slots are numbered 1 through 56 with x increasing first. The orthogonal family is numbered 57 through 112 and is displaced by half a pitch in both axes. Port 29 is at column 5, row 4. Each voltage gap has a 50 ohm reference. For the current map the incident wave is 1 V peak at port 29 and zero at the other matched ports. The displayed S row contains co-polarized responses including the reflection at 29. No transmission line or microstrip model is included.

The pitch is 125 mm and the fins are 300 mm high. The aperture is 105 mm wide with a 25 per metre exponential taper. Each slot is 0.5 mm wide with a 1 mm folded edge and a 24 mm cavity starting 13 mm above the ground. The assumed straight throat is 15 mm. The rectangular gap bridge is 1.5 mm high and centred at 45 mm. The finite PEC ground covers 0.875 square metres. These are engineering choices for this example. Edit the element profile in meshTSA112.m. The array dimensions and 62.5 mm half-pitch are also used by the cache and topology assertions.

### Matrix assembly

The translated-group cache is specific to this single-frequency free-space PEC case. The MEX interface calls the same OpenMoM EFIE routine as the standalone worker. Each cached entry uses two ordered RWG group geometries and their displacement. Group membership includes signed triangle order and free vertices. Translation matching uses a 1 pm grid. Full-precision vertices are passed to the integrator.

A 768 MiB limit applies to cached entries alone. MATLAB also holds the local solve, basis functions and reduced system. Basis files, the sparse basis map, geometry and final results remain on disk. Neither dense local impedance matrices nor pages of pairwise reduced matrices are written during the array solve. All mutual pairs use direct integration followed by the ordinary-transpose Galerkin projection, with reciprocity and translation reuse. ACA is disabled for this case. The mapping checks both ordered triangles and their free vertices. This distinguishes the three independent RWGs that share each segment at a four-way junction. The calculation still uses CBF reduction and is subject to discretization and basis truncation error.

The numerical comparison against the native worker checks the transfer of individual EFIE entries. It does not establish mesh convergence, full-MoM agreement or agreement with antenna measurements.
