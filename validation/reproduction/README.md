# CAESAR OpenCBFM · R2 reproduction

**All seven fresh cases passed.** Total solver time 0:56:42. The archived runs totalled 02:18:43. The regression threshold was a relative norm below 10⁻⁷.

Private review · 26 December 2026 · MATLAB R2026b Update 1 · Windows x64 · MinGW-w64 · cac3771

| Case | Compared quantities | Maximum relative difference | New time | R2 time |
|---|---|---:|---:|---:|
| [SquarePlate](SquarePlate_comparison.json) | reducedRWG, fullRWG, Jtrue, Japprox | 0 | 0:02:17 | 0:07:04 |
| [HBA_CBFM](HBA_CBFM_comparison.json) | Z | 0 | 0:00:48 | 0:02:17 |
| [CBFMethod](CBFMethod_comparison.json) | Z, E | 0 | 0:02:28 | 0:09:46 |
| [MLCBFM](MLCBFM_comparison.json) | Z, E | 0 | 0:04:05 | 0:20:45 |
| [PerturbedInfArray](PerturbedInfArray_comparison.json) | Z | 0 | 0:03:36 | 0:07:10 |
| [HBA48Tiles](HBA48Tiles_comparison.json) | Z, current_A, power_mW | 1.18851e-16 | 0:37:42 | 1:13:44 |
| [TSA112](TSA112_comparison.json) | Z, S, J, ip, vp, xyz, ports, relativeCurrent, radiation_W | 0 | 0:05:47 | 0:17:58 |

## Physical checks

- On the square plate the reduced and direct solutions differ by 1.8189% in coefficient norm and 8.4966% along the centre cuts.
- For the seven Vivaldi tiles the single-level and two-level impedance errors against direct MoM are 0.455931% and 0.000434597%. The corresponding sampled field errors are 4.19917% and 0.0046578%.
- Finite images differ from the repeated excitation on seven finite tiles by 1.17499%.
- The connected array accepts 4.912193 mW at the slot gaps. Fresh far-field integration gives 4.912376 mW, a 0.0037383% imbalance.
- The station accepts 29.89229 mW. Its relative port residual is 3.532e-15. At 170 MHz the minimum Hermitian eigenvalue is 60.13356 Ω and the largest scattering singular value at 50 Ω is 0.906279.

## Interpretation

Each run used a new directory, automatic matrix storage and no prior station checkpoint. Per quantity, the difference is the Euclidean norm of the flattened complex difference divided by the archived norm. The single-level field reference is E105 from VivaldiReference.mat. The station currents use the archived excitation and the newly solved impedance matrix. All six port models passed passivity checks.

The results establish repeatability on this machine. Mesh convergence and experimental accuracy are separate questions. The station has no direct full-MoM reference. Timings are single observations and exclude post-run comparisons. System load was uncontrolled. The total uses unrounded times.

The 42 archived MAT, CSV, JSON and PNG assets matched the original handoff by SHA-256. See [hashes](reference.sha256), [per-quantity differences](differences.csv) and [timings in seconds](timings.csv).

For CBFMethod, the field comparison used the archived 105-mode prediction. Only the relative norm was recorded for that field, so its absolute difference cell is blank. The 48-tile station matched in Z and current. Summing the archived port powers introduced a 3.55 × 10⁻¹⁵ mW rounding difference.

The [original timing series](../benchmarks.csv) and [solver guide](../../docs/OpenCBFM-EM-Guide.pdf) remain unchanged. The hashes use paths relative to the repository root.
