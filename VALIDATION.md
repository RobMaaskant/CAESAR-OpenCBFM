# Numerical evidence

The R2 archive supplies the saved arrays, plots and benchmark observations. Run `check_release` to recompute the comparisons from those arrays. This includes the component suite, port checks, station sensitivity and slot-array checks. Use `check_release(true)` for a native rebuild, both transfer checks and a new 14-port impedance matrix. See [the data notes](validation/README.txt).

| Test | Baseline | Interpretation |
|---|---|---|
| Square plate | 1.819% coefficient difference, 8.497% centre-cut difference | Different observables on the same discretization |
| Seven HBA sites | 0.017605% relative Frobenius difference, 0.047714 Ω largest absolute entry difference | Direct MoM on the smaller array |
| Seven Vivaldi tiles | Single-level 0.456% and two-level 0.000435% matrix errors | [Direct MoM data](validation/EMBRACE-comparison.csv), including angular errors |
| Finite images | 1.175% active impedance difference | Comparison with repeated excitation on seven finite tiles |
| Station | Minimum Hermitian eigenvalue 60.134 Ω, largest scattering singular value 0.90628 at 50 Ω | Passivity at 170 MHz only |
| Connected slots | Port 29 accepts 4.912 mW, recorded radiation check differs by 0.00374% | Power consistency at the slot gaps, with other ports matched to 50 Ω |

For the station, the 10,752-mode matrix differs by 4.74% from the largest retained basis. The last enrichment changes the matrix by 2.05% relative to the preceding solution. The [five-level study](validation/LOFAR-convergence.csv) uses one mesh. A direct station comparison and mesh convergence remain open. The slot geometry is a reconstruction. A connector comparison needs an appropriate feed model.

## Reproduction record

The private preparation build used Windows x64, MATLAB R2026b Update 1 and MinGW-w64. All seven saved cases passed. The two-pass block transfer had zero relative difference. The PEC transfer sample contained 111,556 entries with relative error 1.374 × 10⁻¹⁶. A new seven-site solve reproduced the archived matrix exactly on this installation. The regression tolerance is 10⁻⁷ in relative Frobenius norm. This tolerance checks repeatability against the archived reduced solution. The direct MoM comparison measures a different error.

## Complete rerun on 26 December 2026

**All seven fresh simulations passed in 56 min 42 s of solver time.** All six port impedance matrices matched exactly. The largest relative difference was 1.19 × 10⁻¹⁶ in the station’s summed accepted power.

[Validation summary (PDF)](docs/OpenCBFM-Validation.pdf) · [Full comparison](validation/reproduction/README.md) · [Timings (CSV)](validation/reproduction/timings.csv)

| Case | Compared quantities | Maximum relative difference | New time | R2 time |
|---|---|---:|---:|---:|
| [SquarePlate](validation/reproduction/SquarePlate_comparison.json) | reducedRWG, fullRWG, Jtrue, Japprox | 0 | 0:02:17 | 0:07:04 |
| [HBA_CBFM](validation/reproduction/HBA_CBFM_comparison.json) | Z | 0 | 0:00:48 | 0:02:17 |
| [CBFMethod](validation/reproduction/CBFMethod_comparison.json) | Z, E | 0 | 0:02:28 | 0:09:46 |
| [MLCBFM](validation/reproduction/MLCBFM_comparison.json) | Z, E | 0 | 0:04:05 | 0:20:45 |
| [PerturbedInfArray](validation/reproduction/PerturbedInfArray_comparison.json) | Z | 0 | 0:03:36 | 0:07:10 |
| [HBA48Tiles](validation/reproduction/HBA48Tiles_comparison.json) | Z, current_A, power_mW | 1.18851e-16 | 0:37:42 | 1:13:44 |
| [TSA112](validation/reproduction/TSA112_comparison.json) | Z, S, J, ip, vp, xyz, ports, relativeCurrent, radiation_W | 0 | 0:05:47 | 0:17:58 |

The full batch used revision cac3771, including the default 11-site HBA case. Each call to run_cbfm used a fresh folder, disabled plots, automatic matrix storage and no prior station checkpoint. Times exclude post-run checks. The sum of unrounded times was 3,402.137 s. The [R2 baseline](validation/benchmarks.csv) totalled 2 h 18 min 43 s. Each series has one observation per case and uncontrolled system load. Use `benchmark_cbfm` to measure repeatability.

The complete 1,536-port station matrix and current vector matched exactly. Summing the archived port powers introduced a 3.55 × 10⁻¹⁵ mW rounding difference. All six port models passed passivity checks. The fresh slot-array radiation integral reproduced the archived value and differed from accepted power by 0.00374%. See [individual differences](validation/reproduction/differences.csv) for the numerical comparisons.
