# Passivity of a closely spaced loop array

## What the test measures

A passive PEC antenna in free space cannot supply net power to its feeds. With peak phasors and port impedance Z, accepted power is Iᴴ H I / 2, where H = (Z + Zᴴ) / 2. At a port-current norm of 1 A, the smallest eigenvalue of H divided by two is the least accepted power in watts. A negative value beyond roundoff is a failure even if every diagonal resistance is positive.

The test uses 17 × 17 horizontal PEC loops at 0.80 m pitch, 0.50 m above infinite PEC at 150 MHz. Each loop has a 0.52 × 0.48 m footprint, 40 mm strip width, one feed and 56 RWG unknowns. The ground is treated by images. There is no ACA in this case. This test is separate from the [1.50 m gallery design](../docs/loops.pdf).

## Isolate the source

An 11 × 11 subarray on the same lattice isolates the EFIE assembly. There are 6,776 unknowns, 121 independent port drives and no CBF reduction. Only the integration and reciprocal assembly changed.

| Direct MoM assembly | Minimum eigenvalue of H (Ω) | Negative modes |
|---|---:|---:|
| Three-point far rule, ordered near reactions | −5.488914 × 10⁻⁵ | 4 |
| Seven-point far rule, ordered near reactions | −2.250440 × 10⁻⁶ | 1 |
| Seven-point far rule, reciprocal reactions | +3.047806 × 10⁻⁷ | 0 |

All three relative linear solve residuals were below 2.0 × 10⁻¹⁴. The original full 17 × 17 system failed with both the complex basis and its real span. The real-basis minimum was −7.486885 × 10⁻⁵ Ω. Its port and projected equation residuals were below 2 × 10⁻¹³. This rules out the CBF reduction and linear solver as necessary causes of the failure.

## Why the sign changed

The loop array supports combinations of feed currents whose radiation nearly cancels. Small errors in the mutual interactions can then dominate the remaining power. To separate the terms, hold the original real-basis solution fixed at its worst port excitation. Write the physical unreduced impedance as R + jX, with R and X real. The symmetric part of R contributes to power, as does a spurious skew part of X when the numerical reaction is nonreciprocal.

| Fixed current, 1 A port norm | Contribution to twice the power |
|---|---:|
| R with three-point far integration | −63.755 µΩ |
| R with seven-point far integration | +2.206 µΩ |
| Ordered near interaction asymmetry in X | −11.114 µΩ |

The maximum mismatch between reciprocal entries outside the self block was below 1.7 × 10⁻¹⁶. The self block had a transpose mismatch of 1.92 × 10⁻⁴ in Frobenius norm. The near integral uses different quadratures for test and source. Both ordered reactions approximate the same reciprocal quantity.

The dense-loop driver averages the two near reactions **before projection**, uses seven points on both triangles at large separation, and integrates the smooth sin(kR)/R term with the same rule at every separation, including its limit k at coincidence. It uses a real basis so transpose projection preserves the power form. No impedance eigenvalues are clipped. Other templates retain their benchmark settings.

## Independent power check

Integrate the transverse field of the reconstructed RWG currents over the upper hemisphere, including the opposite horizontal PEC image current. The field calculation uses a 6 × 6 Gauss rule per triangle, independent of the EFIE quadrature. Orders 32 and 48 in cos θ with four times as many azimuth samples gave 1.102794318 µW on the original solution. Its port calculation gave −37.434424 µW. Both values use the same normalized port excitation.

For that same excitation the rebuilt CBFM calculation gives **1.102794584 µW accepted and 1.102794459 µW radiated**, a relative difference of approximately 1.13 × 10⁻⁷. The 17 × 17 reduced system uses 8,670 real basis modes and has no negative resistance eigenvalues. Its relative transpose mismatch is 1.86 × 10⁻¹⁵.

The weakest excitation changes after correction. Keeping different radiation quadratures on the near and far branches gave 30.04 pW at the ports versus 4.21 pW in the field for the intermediate model's weakest mode. Applying a consistent radiation rule brings the final model's weakest-mode results to 4.47 pW accepted and 4.21 pW integrated. The remaining difference is approximately 0.27 pW, or 6.3% relative to the field integral. Treat these powers as near the numerical floor. A positive eigenvalue this small cannot establish accurate prediction of an individual nearly nonradiating mode.

## Full direct comparison

The full 289-port direct solution has a relative residual of 2.45 × 10⁻¹⁴. With no CBFs it gives a minimum resistance eigenvalue of 8.28 × 10⁻¹² Ω. The reduced impedance matrix differs from the direct matrix by 0.00009577% in relative Frobenius norm. The largest entrywise difference is 0.00019082 Ω. Both models use a nominal 150 MHz free-space wavelength of 2 m and the same infinite ground plane.

## Repeat the checks

Use a fresh MATLAB session at the repository root. The stored checks need no native build.

```matlab
check_release
```

For a new solve, rebuild the native programs and MEX interface first. The dense driver checks a 3 × 3 lattice before the full run. Each loop has a 65 mm nominal mesh spacing and a 40 mm strip width. The real-current basis takes the independent real and imaginary parts after the 1/25000 singular value cutoff.

```matlab
CompileAll
[result, folder] = design_aperture('denseLoops', 8);
addpath(fullfile(pwd, 'validation'))
check_dense_loops(folder)
[radiated, accepted] = loop_power(folder, 48)
```

The optional direct solve uses all 16,184 unknowns and 289 right-hand sides. It checks identical translated RWG order, reuses signed translation offsets, and solves without CBFs or ACA. The dense complex system alone occupies about 4.2 GB. The driver checks for 12 GB available before allocating it.

```matlab
[Zfull, residual] = direct_dense_loops(folder);
relative = norm(result.Z - Zfull, 'fro') / norm(Zfull, 'fro')
```

The stored file [dense_loops.mat](dense_loops.mat) contains the complex port matrices Z and Zfull in ohms, the unit-norm regression excitation in amperes and its independently integrated radiated power in watts. The regression uses a 0.1% target on the matrix norm and on the power for that fixed excitation. For the weakest modes assess the absolute power as well. Cancellation near the numerical floor makes a relative ratio sensitive to small changes.

The full MoM comparison shares the kernel, mesh and feed definition. The separate radiation integral checks a different physical observable from the same reconstructed currents. Neither replaces mesh refinement or a measurement. Recheck all tolerances when changing pitch, frequency, basis or geometry.
