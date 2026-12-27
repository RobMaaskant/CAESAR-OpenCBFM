# A blade antenna on a conducting airframe

[Download the coarse validation and local basis study](../../docs/aircraft.pdf)

How much current flows across a wing root when a blade above the cabin transmits? Start with a direct calculation that fits on a laptop. Check the feed, then inspect the currents on both sides of each section boundary.

## Give this to your coding agent

> Read AGENTS.md and docs/API.md. Build an electrically connected PEC airframe inspired by the Boeing 737-800. Use a 1.2 m dorsal blade at 30 MHz. Triangulate curved surfaces with around 1,200 triangles per section. Include adjacent currents when training local bases and use ACA for well-separated interactions. Solve the same mesh with full MoM. Report the feed impedance, relative errors in all and interface currents, conditioning, residual and sensitivity to frequency. Explain how you checked for interior resonances. Show the sections, surface currents and feed detail.

## Iterative CBFM on the curved aircraft

[Compare the surface currents](../../docs/aircraft-comparison.png) or open the [interactive model](../../docs/index.html) and select the aircraft. Switch between full MoM, CBFM + ACA and the magnitude of the complex vector difference. The display uses the full MoM peak as a common reference.

| 30 MHz, 1 V drive | Matrix order | Build | Solve | Input impedance (Ω) |
|---|---:|---:|---:|---:|
| Full MoM | 29,024 | 4,208.33 s | 1,011.82 s | 10.94579 − j124.8890 |
| Iterative CBFM + ACA | 6,882 | 1,602.09 s | 147.51 s | 10.94588 − j124.8891 |

The final square matrix has 94.4% fewer entries. Building and solving took 2.98 times as long for full MoM in these runs. This ratio describes elapsed computation for this implementation and mesh. It does not measure peak memory or isolate the effect of ACA. The full build combines 4,166.5 s of assembly and 41.83 s loading the blocks in a separate reference run. The reduced solve includes all 60 corrections. Both solves used four MATLAB computational threads. Timing excludes postprocessing and independent error checks.

The feed impedance differs by 1.25 parts per million. The relative Euclidean errors are 0.0404% in all complex RWG coefficients and 0.212% on shared edges. For the physical surface current, sum the squared norm of the complex vector difference at each triangle centroid weighted by triangle area. Divide by the analogous full MoM sum and take the square root. The result is 0.137%. Agreement at the feed alone would miss this difference.

The iterative solver builds from scratch. It stores self and 23 touching pairs in memory and compresses 113 other pairs using ACA at 1e-6. It sampled 18,914,540 of 328,485,084 entries across those pairs. Each section responds to 72 directions with two transverse polarizations and the local feed where present. Fields from neighbouring primary currents drive secondary currents. The two relative SVD cutoffs are 1e-6 and 1e-5. The initial 4,842 modes grow as local solves correct the residual. No saved matrix blocks are required for this path.

The relative residual against the compressed operator was 6.41e-5. Applying the full operator independently gave 0.001534, both relative to the drive norm. The direct solve gave 3.35e-14 and an estimated 1-norm condition number of 178,198. This single frequency cannot rule out a nearby resonance. The sweep below applies only to the faceted geometry.

## Geometry

Use the [Boeing airport planning drawing, §2.2.11](https://www.boeing.com/content/dam/boeing/v2/airports/acaps/737_RevA.pdf#page=59) for the length of 39.47 m and span of 34.32 m without winglets. The [illustrative three-view drawing](https://commons.wikimedia.org/wiki/File:Boeing_737-800_v1.0.png) by Julien.scavini ([CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/)) helped locate the engines and interpret the silhouette. Neither drawing is bundled. The MATLAB generators create an approximate research geometry. The antenna and operating frequency are illustrative.

The curved version interpolates squared radius along the fuselage axis and samples elliptical sections. The number of points around each end decreases towards the pole. Cambered wings and stabilizers are thin sheets. The vertical fin is planar. Open nacelles connect through pylons. There are no windows, landing gear, internal structures, dielectric materials or ground plane. The blade is 0.36 m wide and 1.2 m high, starting 10 m aft of the nose. A 1 V delta gap drives a line 0.3 m above the skin. Four edge currents with consistent orientation sum to the feed current on the fine mesh.

## Run in MATLAB

From the repository root, build once with CompileAll. Keep the output folder on a local disk.

```matlab
addpath('examples/aircraft')
[v,t,s,feed] = aircraft_refined();
figure
patch('Vertices',v,'Faces',t,'FaceVertexCData',s,'FaceColor','flat','EdgeAlpha',0.15)
axis equal tight
view(3)
rotate3d on
small = run_aircraft();
% Optional large calculations after checking the small example
reduced = run_aircraft_adaptive();
folder = tempname;
reference = run_aircraft_full(folder,false,30,72,1e-6,true);
comparison = compare_aircraft(reference,reduced);
```

The first solve uses a separate faceted model with 1,272 triangles and 1,850 RWGs. It checks the ACA sampler against a separately assembled direct matrix. The curved model has 19,504 triangles, 29,024 RWGs and 636 interface RWGs across 17 connected sections. At 30 MHz its longest edge is 0.729 m. Changing both shape and density means these two models cannot establish mesh convergence.

The full solve saves 153 upper-triangle blocks. Allow at least 9 GB free disk space and substantial RAM for factorization. Use an empty folder for each frequency or changed mesh. Repeating the same command after interruption reuses complete blocks. The solver checks the support table, section ownership, wavenumber and kernel source before reuse. Rebuild and start in a fresh folder after compiler or binary changes.

## Separate fixed-basis experiments

The following training options apply to run_aircraft_full with its sixth argument false. The iterative solver above uses its own primary and secondary training.

Each RWG belongs to one section and retains both triangle supports. Local training uses plane-wave moments, seam and port excitations on the section and a one-RWG collar. SVD of real and imaginary responses gives a real basis. Separated bounding boxes more than 4 m apart are candidates for ACA. The full comparison replays ACA on exact saved blocks to measure approximation error. Its sample count describes requested entries. Its time includes access to precomputed data and cannot establish an ACA speedup.

The reference uses all RWGs with no ACA or basis reduction. It exploits complex transpose symmetry. Block elimination pivots within diagonal blocks. The solver checks the relative residual against the original blocks and estimates the unscaled 1-norm condition number using the factored inverse. The reduced matrix has a different basis, so compare trends within each system. A small residual shows the equations were solved accurately in a backward-error sense. It does not exclude strong sensitivity to perturbations.

For frequency checks, call run_aircraft_full with a separate folder and the desired frequency in MHz. The second input selects the coarse model when true. Check for sharp condition peaks, rapid changes in current and unstable impedance. Refine the frequency grid and mesh around suspicious peaks. Examine where the sensitive currents concentrate. Open sheets and the antenna prevent a simple closed-body interpretation. Avoid assigning a peak to an interior resonance without corroboration from an independent formulation or cavity analysis. Agreement with the same-kernel MoM reference measures the reduction error only.

## Which fields generate the local basis?

The default training set uses 12 azimuths at elevations 0° and approximately 49.46°. Each of these 24 phase directions multiplies the three Cartesian components of the integrated RWG moment. The phase uses the common-edge midpoint. This includes longitudinal tests. It is an inexpensive approximation to spatially varying drives.

For a transverse plane-wave spectrum, supply a positive fourth argument. A Fibonacci sphere gives directions with two orthogonal transverse polarizations each. A seven-point triangle rule integrates the phase against the RWGs. Both approaches also drive individual seam and port rows. The solve includes the section and a one-RWG collar on neighbouring sections. Restrict its snapshots to the owned RWGs, normalize each column and apply SVD to the concatenated real and imaginary parts. The fifth argument sets the relative singular-value cutoff.

```matlab
folder = fullfile(tempdir,'airframeSmall');
a = run_aircraft_full(folder,true,30,0,1e-4);
b = run_aircraft_full(folder,true,30,72,1e-6);
```

### Faceted model at 30 MHz

All errors are relative to the same 1,850-unknown full MoM system. The first two errors use the complex RWG coefficient vectors. The interface column restricts both vectors to the 102 shared RWGs.

| Training directions | Cutoff | Modes | All coefficients | Interface | Input impedance |
|---|---:|---:|---:|---:|---:|
| Midpoint | 0.0001 | 999 | 3.261% | 1.266% | 0.0078% |
| Midpoint | 1e-06 | 1310 | 2.409% | 0.832% | 0.0070% |
| 24 transverse | 0.0001 | 891 | 3.553% | 0.905% | 0.0053% |
| 24 transverse | 1e-06 | 1134 | 2.551% | 0.848% | 0.0070% |
| 36 transverse | 0.0001 | 933 | 13.050% | 2.231% | 0.0140% |
| 36 transverse | 1e-06 | 1247 | 3.424% | 0.836% | 0.0070% |
| 72 transverse | 0.0001 | 954 | 15.751% | 1.137% | 0.0162% |
| 72 transverse | 1e-06 | 1323 | 1.071% | 0.831% | 0.0070% |

The transverse grids are not nested. More directions alone did not guarantee lower error. With 72 directions at 1e-6, 95.4% of the squared coefficient discrepancy lies in RWGs whose first triangle centroid is aft of x = 38 m. The 1.07% coefficient error is distinct from an area-weighted current error.

[Compare currents for the default coarse run](../../docs/coarse-comparison.png). The map uses centroid current magnitudes. Its difference panel subtracts complex vectors before taking magnitudes. The area-weighted relative error is 3.653%.

### Conditioning of the faceted model

| MHz | Estimated full condition number (1-norm) | Full input impedance (ohm) |
|---:|---:|---:|
| 29.7 | 61,661,224 | 13.6596 - j136.1009 |
| 30.0 | 61,047,318 | 13.9062 - j133.5541 |
| 30.3 | 60,450,996 | 14.1404 - j131.0628 |

At 30 MHz the explicit 1-norm condition number matched the estimate to eight significant figures. The 2-norm condition number was 2.87 × 10⁷. The weakest right singular vector concentrated at the tail where edges reach 6.2 mm. Symmetric scaling by inverse square roots of column 1-norms reduced the 1-norm condition number to 579,165. The three samples show no central peak, but they cannot exclude a narrow resonance. The curved model changes the smallest edge to 60.5 mm and has the single-frequency condition estimate reported above.
