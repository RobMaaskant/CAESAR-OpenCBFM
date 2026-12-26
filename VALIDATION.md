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

The other six complete simulations were not rerun during packaging. The [single-run timings](validation/benchmarks.csv) belong to the supplied baseline. Use `benchmark_cbfm` to measure a particular installation.
