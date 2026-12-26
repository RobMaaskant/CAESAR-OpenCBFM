# CAESAR OpenCBFM

## Large-scale antenna arrays.

Compute mutual coupling, surface currents and radiation patterns for finite arrays of perfectly conducting antennas. OpenCBFM uses the characteristic basis function method to reduce the electric field integral equation built with the OpenMoM kernel. MATLAB controls the simulation. Native C++ workers and a MEX kernel perform the block calculations.

**[Start here](START_HERE.md) · [Solver manual](MANUAL.md) · [Illustrated guide](docs/OpenCBFM-EM-Guide.pdf) · [Accuracy and runtime](docs/OpenCBFM-Validation.pdf)**

| One tile • 16 crossed dipoles | Full station • 768 dual-polarized sites |
|---|---|
| ![Surface current magnitude on the driven tile and its continuous screen](docs/station-tile.png) | ![Surface current magnitude on the 48 finite screens and crossed dipoles](docs/station-levels.png) |

**Explore without MATLAB.** Download and extract the ZIP, then open **docs/index.html** in a browser. Rotate the model and switch between the full station, one tile and one element. **Surface current** shows the computed current magnitude on the metal. Point or tap to read A/m. **Port levels** shows feed magnitudes per site. See [the display conventions](MANUAL.md#surface-currents-in-3d). The experiment tabs also include current distributions, impedance plots and radiation patterns.

## Run your first simulation

You need 64-bit Windows, MATLAB and the MATLAB Support for MinGW-w64 C/C++ Compiler add-on for the native build. Set the current folder to the directory containing [first_array.m](first_array.m). Select MinGW-w64 if prompted.

```matlab
mex -setup C++
CompileAll
[Z, folder] = first_array(7);
```

Expect **14 ports at 150 MHz** and a first self-impedance near **105.19 + j149.84 Ω**. The first-column plot overlays the supplied direct MoM result. The full complex matrices differ by **0.0176%** in relative Frobenius norm. Try `first_array(11)` for the larger line. Follow [the worked example](START_HERE.md) to change spacing, find the output files and check your results.

## How much accuracy does the reduced model retain?

For seven Vivaldi tiles on the same mesh, the single-level 105-mode model differs from direct MoM by 0.456% in impedance and 4.20% in sampled field. Enriching the first basis to 875 modes and then reducing it to 532 gives 0.000435% and 0.00466%, respectively. See [the comparison data](validation/EMBRACE-comparison.csv) and [the numerical checks](VALIDATION.md).

![Relative complex field error against direct MoM by angle](docs/field-error.png)

The station has no direct full-MoM reference. Its 10,752-mode impedance matrix differs by 4.74% from the largest tested basis on the same mesh. Port passivity at 170 MHz and basis sensitivity answer different questions.

## Choose a model

| Project | Question | Example output |
|---|---|---|
| [SquarePlate](Projects/SquarePlate/EM_Main.m) | How well are local currents resolved? | [Centre cuts](validation/plots/SquarePlate_cuts.png) |
| [HBA_CBFM](Projects/HBA_CBFM/EM_Main.m) | What changes at the edge of a line? | [Pattern cuts](validation/plots/HBA_CBFM_patterns.png) |
| [CBFMethod](Projects/EMBRACE/CBFMethod.m) | Which ports couple across tiles? | [Vivaldi currents](validation/plots/CBFMethod_current.png) |
| [MLCBFM](Projects/EMBRACE/MLCBFM.m) | What survives a second reduction? | [Impedance matrix](validation/plots/MLCBFM_Z.png) |
| [PerturbedInfArray](Projects/EMBRACE/PerturbedInfArray.m) | How well do finite images reproduce active impedance? | [Impedance](validation/plots/PerturbedInfArray_Z.png) |
| [HBA48Tiles](Projects/LOFAR/HBA48Tiles.m) | How sensitive is the station to basis size? | [Five basis sizes](validation/LOFAR-convergence.csv) |
| [TSA112](Projects/EMBRACE/TSA112.m) | Where does power couple in connected slots? | [Coupling maps](validation/plots/TSA112_coupling.png) |

## Plan an experiment

The seven example runs totalled **56 min 42 s** on a Dell Pro 14 Plus PB14250, Intel Core Ultra 7 255U (12 cores, 14 logical processors), 32 GB RAM, Windows 11 Education x64 build 26300, MATLAB R2026b Update 1 and MinGW-w64. These are [single-run timings](validation/reproduction/timings.csv). For the saved-data checks alone, run `check_release` in MATLAB without compiling.

To extend a case with a coding agent, open the repository and ask it to read [AGENTS.md](AGENTS.md). Use the prompts in the offline explorer or adapt this one.

> Compare the single-level and two-level Vivaldi models. Plot angular field error for both polarizations and explain why an accurate impedance matrix alone does not guarantee accurate fields. Use the same sampling grid and report the worst drive, units and limitations.

## Develop and cite

Read [the contribution guide](CONTRIBUTING.md) and [citation metadata](CITATION.cff). Cite the exact commit used for a study. The license files cover original [software under MIT](LICENSE) and [educational material under CC BY 4.0](LICENSE-DOCUMENTATION). Preserve the [OpenMoM notice](src/buildmomblock/OpenMoM-LICENSE.txt) and [research acknowledgement](ACKNOWLEDGEMENTS.txt). Third-party rights remain with their holders.

The LOFAR and EMBRACE examples build on doctoral research conducted at ASTRON, the Netherlands Institute for Radio Astronomy.
