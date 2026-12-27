# CAESAR OpenCBFM

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25683635.svg)](https://doi.org/10.5281/zenodo.25683635)

## Large-scale electromagnetics. *Fewer unknowns.*

[Interactive website](https://robmaaskant.github.io/CAESAR-OpenCBFM/) · [Download v0.1.0](https://github.com/RobMaaskant/CAESAR-OpenCBFM/releases/download/v0.1.0/CAESAR-OpenCBFM-0.1.0.zip) · [Release notes](https://github.com/RobMaaskant/CAESAR-OpenCBFM/releases/tag/v0.1.0)

From antennas installed on aircraft to entire radio telescope stations. Build your own accelerated electromagnetic simulator using AI coding agents and the Characteristic Basis Function Method.

Download and extract the ZIP, then open `docs/index.html` in a browser. Choose **Animate J** to follow a signed current component through one cycle, or **3D pattern** to rotate the radiation surface with the antenna. Station currents start with the first tile driven. The patterns start with all 48 tiles driven at broadside. See [field display conventions](docs/API.md#interactive-fields).

Compute mutual coupling, surface currents and radiation patterns for finite arrays and other perfectly conducting structures. OpenCBFM uses the characteristic basis function method to reduce the electric field integral equation built with the OpenMoM kernel. MATLAB controls the simulation. Native C++ workers and a MEX kernel perform the block calculations.

**[Start here](START_HERE.md) · [Solver manual](MANUAL.md) · [Illustrated guide](docs/OpenCBFM-EM-Guide.pdf) · [Accuracy and runtime](docs/OpenCBFM-Validation.pdf)**

## Build an array from a prompt

**Metal only.** The electric field integral equation (EFIE) models perfect electric conductors (PEC) in free space. Some templates include a finite metal screen or an infinite PEC ground plane. Dielectric substrates, layered media, lossy materials and volumetric models are outside this solver's scope.

1. Give the ZIP to a coding agent with file access, or extract it and open the folder in the agent. The archive contains the context and examples. Bring your own agent.
2. Paste this prompt and change the layout or design question.

> Extract the CAESAR OpenCBFM ZIP and read AGENTS.md, START_HERE.md and docs/API.md. Build a new project in my_projects/L_array using five aligned crossed dipoles in an L, three per arm sharing a corner, at 0.90 m pitch and 150 MHz above infinite PEC. Make pitch editable. Compare corner and tip coupling for both polarizations. Check the full impedance matrix against direct MoM. Deliver runnable MATLAB, data, plots and a PDF with geometry, setup, versions, checks and limitations. Preserve the templates and identify anything you could not run.

3. Review the geometry and port order before interpreting results. A local MATLAB installation and compiled kernels are needed to solve. Without them the agent can prepare code and inspect saved results. See [the interface](docs/API.md), [more prompts](prompts/README.md) and [the interactive projects](docs/index.html).

## Validate a small array first

For every new element or layout, solve a small representative array with both CBFM and direct MoM. Match the metal mesh, excitation, feed order, ground, frequency and solver parameters. Choose tolerances for the requested observables before scaling up. Compare complex matrices in relative Frobenius norm and give the largest absolute difference in ohms. Check fields directly when claiming field accuracy.

Repeat the passivity and reciprocity checks on the full array. A small-array comparison cannot bound full-array error. Investigate failed checks before using the result. Test mesh refinement and basis sensitivity separately for design decisions.


## Closely spaced loops

The [0.80 m passivity test](validation/DENSE_LOOPS.md) compares a 289-port reduced model with direct MoM on all 16,184 current unknowns. It also checks power by integrating the radiation from a weakly radiating excitation. Run `check_release` to verify the stored results.

## Beyond arrays

[Blade on a 737-inspired airframe](examples/aircraft/README.md) · [curved mesh](examples/aircraft/aircraft_refined.m) · [iterative solver](examples/aircraft/run_aircraft_adaptive.m) · [surface currents](docs/aircraft-comparison.png). Inspect the 17 sections and their shared junctions. Start with the small model before allocating the full matrix.

## Two large aperture studies

Both use the EFIE at 150 MHz in free space above an infinite PEC ground plane. The examples apply a Gaussian voltage taper V = exp(−3(x²+y²)/a²) volts, where a is the maximum absolute site coordinate. All feed phases are zero. Current maps combine the unit-voltage solutions, with a single colour scale for the entire aperture.

- [289 rectangular loops](docs/loops.pdf) · [driver](examples/loops/run_loops.m) · [data](examples/loops/data.mat). First solve nine loops at 1.50 m pitch. The relative impedance difference against direct MoM is 0.00000857%.
- [253 director stacks](docs/directors.pdf) · [driver](examples/directors/run_directors.m) · [data](examples/directors/data.mat). First solve a five-site cross at 1.05 m pitch. The relative difference is 0.0130%. Two passive strips per site bring the total to 759 conductors.

Run check_release to repeat the comparisons and test the full port spaces from saved matrices. The two small-array errors quantify basis reduction for the specified meshes. The large models lack a full direct reference. Inspect the PDF checks before using the results.

### Two introductory designs

| Layout | First-polarization coupling | Relative impedance error against direct MoM |
|---|---|---|
| [3 × 3 grid](docs/grid.pdf) · [run](examples/grid/run_grid.m) | Nearest neighbours along x and y, 41.81 and 35.23 Ω | 0.00146% |
| [Irregular ring](docs/ring.pdf) · [run](examples/ring/run_ring.m) | Sites 2 and 4, 31.69 and 2.77 Ω | 0.0000392% |

Both use 150 MHz, aligned crossed dipoles and an infinite PEC ground plane. The error is the Frobenius norm of the matrix difference divided by the direct MoM norm on the same mesh. This checks reduction only.

Credits: ASTRON, LOFAR project (station) · Credits: ASTRON, EMBRACE project (tiles and slots)

| One tile • 16 crossed dipoles | Full station • 768 dual-polarized sites |
|---|---|
| ![Surface current magnitude on the driven tile and its continuous screen](docs/station-tile.png) | ![Surface current magnitude on the 48 finite screens and crossed dipoles](docs/station-levels.png) |

**Explore without MATLAB.** Download and extract the ZIP, then open **docs/index.html** in a browser. Rotate the model and switch between the full station, one tile and one element. **Surface current** shows the computed current magnitude on the metal. Pause and point or tap to read A/m. See [the display conventions](MANUAL.md#surface-currents-in-3d). The template tabs also include current distributions, impedance plots and radiation patterns.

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

Before the reciprocal integration update, the seven example runs totalled **56 min 42 s** on a Dell Pro 14 Plus PB14250, Intel Core Ultra 7 255U (12 cores, 14 logical processors), 32 GB RAM, Windows 11 Education x64 build 26300, MATLAB R2026b Update 1 and MinGW-w64. These are [single-run timings](validation/reproduction/timings.csv). For the saved-data checks alone, run `check_release` in MATLAB without compiling.

To extend a case with a coding agent, open the repository and ask it to read [AGENTS.md](AGENTS.md). Use the prompts in the offline explorer or adapt this one.

> Compare the single-level and two-level Vivaldi models. Plot angular field error for both polarizations and explain why an accurate impedance matrix alone does not guarantee accurate fields. Use the same sampling grid and report the worst drive, units and limitations.

## From radio astronomy to an antenna on an aircraft

How do 768 crossed dipoles respond to a signal from the sky? Rob Maaskant and collaborators studied how antennas interact in large arrays during the LOFAR and EMBRACE projects. His doctoral research at ASTRON, the Netherlands Institute for Radio Astronomy, led to the 2010 Eindhoven University of Technology dissertation [*Analysis of Large Antenna Systems*](https://doi.org/10.6100/IR674892). Appendix F describes the earlier CAESAR software.

OpenCBFM adapts parts of the CAESAR 2.5 implementation and incorporates an OpenMoM integration kernel. See the [source acknowledgements](ACKNOWLEDGEMENTS.txt).

More than 15 years later, AI coding agents helped extend those methods to a different question. How does an aircraft change the radiation of a small antenna above its cabin? The [aircraft study](examples/aircraft/README.md), prompt-driven projects and interactive 3D views are later developments. Compare the aircraft currents with direct MoM, then switch to the telescope to see what changes when 48 tiles are driven in phase.

## Develop and cite

Maaskant, R. (2026). *CAESAR OpenCBFM* (v0.1.0) [Software]. Zenodo. [https://doi.org/10.5281/zenodo.25683636](https://doi.org/10.5281/zenodo.25683636)

See the [release notes](CHANGELOG.md) for what changed.

Read [the contribution guide](CONTRIBUTING.md) and [citation metadata](CITATION.cff). Cite the exact commit used for a study. The license files cover original [software under MIT](LICENSE) and [educational material under CC BY 4.0](LICENSE-DOCUMENTATION). Preserve the [OpenMoM notice](src/buildmomblock/OpenMoM-LICENSE.txt) and [research acknowledgement](ACKNOWLEDGEMENTS.txt). Third-party rights remain with their holders.
