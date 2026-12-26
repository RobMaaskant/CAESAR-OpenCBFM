# Numerical evidence

The repository includes saved arrays and plots for all seven cases. Run `check_release` to recompute the comparisons from those arrays. This includes the component suite, port checks, station sensitivity and slot-array checks. Use `check_release(true)` for a native rebuild, both transfer checks and a new 14-port impedance matrix. See [the data notes](validation/README.txt).

| Test | Baseline | Interpretation |
|---|---|---|
| Square plate | 1.819% coefficient difference, 8.497% centre-cut difference | Different observables on the same discretization |
| Seven HBA sites | 0.017605% relative Frobenius difference, 0.047714 Ω largest absolute entry difference | Direct MoM on the smaller array |
| Seven Vivaldi tiles | Single-level 0.456% and two-level 0.000435% matrix errors | [Direct MoM data](validation/EMBRACE-comparison.csv), including angular errors |
| Finite images | 1.175% active impedance difference | Comparison with repeated excitation on seven finite tiles |
| Station | Minimum Hermitian eigenvalue 60.134 Ω, largest scattering singular value 0.90628 at 50 Ω | Passivity at 170 MHz only |
| Connected slots | Port 29 accepts 4.912 mW, recorded radiation check differs by 0.00374% | Power consistency at the slot gaps, with other ports matched to 50 Ω |

For the station, the 10,752-mode matrix differs by 4.74% from the largest retained basis. The last enrichment changes the matrix by 2.05% relative to the preceding solution. The [five-level study](validation/LOFAR-convergence.csv) uses one mesh. A direct station comparison and mesh convergence remain open. The slot geometry is a reconstruction. A connector comparison needs an appropriate feed model.


## Weak radiation modes

See [the dense loop study](validation/DENSE_LOOPS.md) for controlled integration tests and an independent field integral.

## Two large aperture studies

Both use the EFIE at 150 MHz in free space above an infinite PEC ground plane. The examples apply a Gaussian voltage taper V = exp(−3(x²+y²)/a²) volts, where a is the maximum absolute site coordinate. All feed phases are zero. Current maps combine the unit-voltage solutions, with a single colour scale for the entire aperture.

- [289 rectangular loops](docs/loops.pdf) · [driver](examples/loops/run_loops.m) · [data](examples/loops/data.mat). First solve nine loops at 1.50 m pitch. The relative impedance difference against direct MoM is 0.00000857%.
- [253 director stacks](docs/directors.pdf) · [driver](examples/directors/run_directors.m) · [data](examples/directors/data.mat). First solve a five-site cross at 1.05 m pitch. The relative difference is 0.0130%. Two passive strips per site bring the total to 759 conductors.

Run check_release to repeat the comparisons and test the full port spaces from saved matrices. The two small-array errors quantify basis reduction for the specified meshes. The large models lack a full direct reference. Inspect the PDF checks before using the results.

See [the scope and spacing limits](docs/API.md) for the dense loop case.

## Validate a small array first

For every new element or layout, solve a small representative array with both CBFM and direct MoM. Match the metal mesh, excitation, feed order, ground, frequency and solver parameters. Choose tolerances for the requested observables before scaling up. Compare complex matrices in relative Frobenius norm and give the largest absolute difference in ohms. Check fields directly when claiming field accuracy.

Repeat the passivity and reciprocity checks on the full array. A small-array comparison cannot bound full-array error. Investigate failed checks before using the result. Test mesh refinement and basis sensitivity separately for design decisions.

## Angular error against full MoM

![Field errors at 19 polar angles](docs/field-error.png)

Each point pools 72 azimuths, three components and 21 excitations at a single polar angle. Run `check_vivaldi` in the validation directory to regenerate this figure. The direct calculation shares the mesh and EFIE kernel. This isolates basis-reduction error from mesh error.

## Reproduction record

The native build used Windows x64, MATLAB R2026b Update 1 and MinGW-w64. All seven saved cases passed. The two-pass block transfer had zero relative difference. The PEC transfer sample contained 111,556 entries with relative error 1.374 × 10⁻¹⁶. A new seven-site solve reproduced the archived matrix exactly on this installation. The regression tolerance is 10⁻⁷ in relative Frobenius norm. This tolerance checks repeatability against the archived reduced solution. The direct MoM comparison measures a different error.

## Complete rerun on 26 December 2026

The seven solver calls took 56 min 42 s. The table below checks repeatability against saved calculations. Use the physical comparisons above to judge the accuracy of the reduction.

[Validation summary (PDF)](docs/OpenCBFM-Validation.pdf) · [Full comparison](validation/reproduction/README.md) · [Timings (CSV)](validation/reproduction/timings.csv)

Dell Pro 14 Plus PB14250 · Intel Core Ultra 7 255U (12 cores, 14 logical processors) · 32 GB RAM<br>
Windows 11 Education x64 (build 26300) · MATLAB R2026b Update 1 · MinGW-w64

| Case | Compared quantities | Maximum relative difference | Computation time |
|---|---|---:|---:|
| [SquarePlate](validation/reproduction/SquarePlate_comparison.json) | reducedRWG, fullRWG, Jtrue, Japprox | 0 | 0:02:17 |
| [HBA_CBFM](validation/reproduction/HBA_CBFM_comparison.json) | Z | 0 | 0:00:48 |
| [CBFMethod](validation/reproduction/CBFMethod_comparison.json) | Z, E | 0 | 0:02:28 |
| [MLCBFM](validation/reproduction/MLCBFM_comparison.json) | Z, E | 0 | 0:04:05 |
| [PerturbedInfArray](validation/reproduction/PerturbedInfArray_comparison.json) | Z | 0 | 0:03:36 |
| [HBA48Tiles](validation/reproduction/HBA48Tiles_comparison.json) | Z, current_A, power_mW | 1.18851e-16 | 0:37:42 |
| [TSA112](validation/reproduction/TSA112_comparison.json) | Z, S, J, ip, vp, xyz, ports, relativeCurrent, radiation_W | 0 | 0:05:47 |

The batch used revision cac3771 and the default 11-site HBA case. Each case ran once in a new folder with figures disabled and automatic matrix storage. The station started without checkpoints. The total uses unrounded times and excludes compilation and post-run checks. System load was uncontrolled. Use `benchmark_cbfm` to repeat measurements.

All six port models passed passivity checks. The fresh slot-array radiation integral reproduced the archived value and differed from accepted power by 0.00374%. See [individual differences](validation/reproduction/differences.csv) for the numerical comparisons.


## Installed antenna at 30 MHz

[Airframe benchmark and reproduction steps](examples/aircraft/README.md) · [Current comparison](docs/aircraft-comparison.png). The 29,024-unknown comparison tests the reduction on a shared PEC mesh. Its area-weighted surface-current difference is 0.137%. The full and reduced calculations share the same integration kernel.

The seven template timings in the reproduction records describe the archived runs. The current drivers default to reciprocal integration. See [integration settings](docs/API.md) before comparing elapsed times or changing quadrature.
