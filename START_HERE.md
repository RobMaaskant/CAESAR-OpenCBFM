# Your first array in MATLAB

## Build an array from a prompt

**Metal only.** The electric field integral equation (EFIE) models perfect electric conductors (PEC) in free space. Some templates include a finite metal screen or an infinite PEC ground plane. Dielectric substrates, layered media, lossy materials and volumetric models are outside this solver's scope.

1. Give the ZIP to a coding agent with file access, or extract it and open the folder in the agent. The archive contains the context and examples. Bring your own agent.
2. Paste this prompt and change the layout or design question.

> Extract the CAESAR OpenCBFM ZIP and read AGENTS.md, START_HERE.md and docs/API.md. Build a new project in my_projects/L_array using five aligned crossed dipoles in an L, three per arm sharing a corner, at 0.90 m pitch and 150 MHz above infinite PEC. Make pitch editable. Compare corner and tip coupling for both polarizations. Check the full impedance matrix against direct MoM. Deliver runnable MATLAB, data, plots and a PDF with geometry, setup, versions, checks and limitations. Preserve the templates and identify anything you could not run.

3. Review the geometry and port order before interpreting results. A local MATLAB installation and compiled kernels are needed to solve. Without them the agent can prepare code and inspect saved results. See [the interface](docs/API.md), [more prompts](prompts/README.md) and [the interactive projects](docs/index.html).

## Validate a small array first

For every new element or layout, solve a small representative array with both CBFM and direct MoM. Match the metal mesh, excitation, feed order, ground, frequency and solver parameters. Choose tolerances for the requested observables before scaling up. Compare complex matrices in relative Frobenius norm and give the largest absolute difference in ohms. Check fields directly when claiming field accuracy.

Repeat the passivity and reciprocity checks on the full array. A small-array comparison cannot bound full-array error. Investigate failed checks before using the result. Test mesh refinement and basis sensitivity separately for design decisions.


## MATLAB walkthrough

**Goal** — solve seven crossed dipoles at 150 MHz, inspect a 14 × 14 complex impedance matrix and compare it with direct MoM. Then extend the line to eleven sites. The time listed for the 11-site benchmark excludes the separate seven-site example.

## 1. Explore before compiling

Extract the entire ZIP into a writable local folder. Open **docs/index.html** directly in a browser. Choose *Radio telescope → 3D currents → One element* to see both polarizations. Choose *Vivaldi tiles → Seven tiles* to see the repeated structure. Drag to rotate, use + and − to zoom, or focus the canvas and use the arrow keys. Pause rotation and point or tap on a triangle to read A/m and dB relative to the model peak. Change the range to 120 dB to reveal weaker induced currents on distant screens. Use **Mesh** to inspect triangle edges.

With MATLAB alone, set Current Folder to the directory containing [first_array.m](first_array.m) and [CompileAll.m](CompileAll.m). Run `check_release` to check the saved data. For an angular comparison without a new solve, run

```matlab
cd validation
check_vivaldi
cd ..
```

Look for the two-level field difference of about 0.00466% against direct MoM. See [the numerical evidence](VALIDATION.md) for what each test establishes.

## 2. Build once

The supplied native build targets 64-bit Windows. The tested configuration uses MATLAB R2026b Update 1 and the **MATLAB Support for MinGW-w64 C/C++ Compiler** add-on. Install the add-on in MATLAB, then select MinGW-w64 when prompted.

```matlab
mex -setup C++
CompileAll
test_cbfm
```

Wait for **Build complete** and **CBFM component checks passed**. The build writes the native workers and pecTile.mexw64 into bin/. Rebuild after changing native sources or switching MATLAB releases. The MATLAB Compiler application deployment product is unnecessary.

## 3. Run a small antenna problem

```matlab
[Z, folder] = first_array(7);
size(Z)
Z(1,1)
```

The [starter function](first_array.m) calls `run_cbfm('HBA_CBFM', false, 7)`, reads the port matrix, checks passivity and plots the first column against [the supplied direct solution](validation/MoM7.mat). The starter suppresses the solver’s extra figures. To display the mesh and the solver plots, call `run_cbfm('HBA_CBFM', true, 7)` instead. That launches another solve.

![First impedance column for seven dual-polarized sites, comparing CBFM with direct MoM](docs/first-array.png)

| Inspect | Expected value with the supplied inputs | Why it matters |
|---|---|---|
| Matrix size | 14 × 14 | Each site contributes two orthogonal feeds. |
| First self-impedance | 105.1899 + j149.8438 Ω | Compare with 105.2167 + j149.8823 Ω from direct MoM. |
| Relative matrix difference | 0.017605% | The Frobenius norm includes all 196 complex entries. |
| Largest absolute difference | 0.047714 Ω | A separate measure of the worst individual entry. |
| Negative power modes | 0 | All port-current combinations give nonnegative accepted power to numerical precision at this frequency. |

The plotted magnitudes overlap closely. The error calculation uses complex values, including phase. The first column represents port impedances for a unit current at port 1 with all other port currents zero. The first site is central. Sites then run outwards on the negative x side and then the positive x side. Each successive pair of ports belongs to one site.

To reopen a result without solving again, keep the returned folder path and load its file.

```matlab
file = fullfile(folder, 'EM_Output', 'EngineDataFreqNo1.mat');
data = load(file, 'Zant', 'Const');
Z = data.Zant;
disp(data.Const.Freq)
```

## 4. Change one thing

Run `[Z11, folder11] = first_array(11);`. The pitch, frequency and feed definitions stay fixed. Expect a 22 × 22 matrix, with the first self-impedance near 105.0712 + j149.8285 Ω. The starter omits the direct overlay because the reference has only seven sites. Use `first_array(11, false)` for a run without figures.

## 5. Set up your own main script

Use a separate working copy for a modified project. Leave the supplied reference data unchanged. The roles of the files are different.

| File | What to set or inspect |
|---|---|
| [first_array.m](first_array.m) | A small driver that selects the case, reads results and makes the comparison. |
| [run_cbfm.m](run_cbfm.m) | Chooses the correct project directory, sets native paths and creates an isolated output folder. Its line-array input accepts 7 or 11 sites. |
| [Projects/HBA_CBFM/EM_Main.m](Projects/HBA_CBFM/EM_Main.m) | Defines geometry, frequency, basis, drives and requested observables. Edit this file in the working copy for the exercise below. |

**Exercise — change the pitch from 0.80 m to 0.85 m.** Keep the template intact. Supply the coordinates directly, with the centre site first.

```matlab
x = 0.85 * [0 -1 -2 -3 1 2 3].';
[Z85, folder85] = design_array([x zeros(7, 1)], [], false);
a = load(fullfile(folder85, 'EM_Output', 'EngineDataFreqNo1.mat'), 'Zant');
check_port_passivity(a.Zant)
plot(1:14, abs(a.Zant(:,1)), 'o-')
xlabel('Port index')
ylabel('|Z(n, 1)| (ohm)')
```

For the 0.85 m test, the solver returned **95.5587 + j144.7006 Ω** at port 1. The nearest co-polarized feed is port 3. Its mutual impedance magnitude |Z₃₁| went from **66.2051 Ω to 51.7199 Ω** at 150 MHz. Use `abs(a.Zant(3,1))` to check this number.

Compare the two first columns to study the effect of spacing. That change is a design effect. To measure reduction error at the new spacing, run `comparison = compare_planar(folder85);` with the same mesh, excitation and port order.

### Walk through EM_Main.m in order

1. **Frequency and environment.** `Const.Freq` is in Hz. `Const.InfGndPlane` enables an ideal infinite ground plane here. The station uses explicitly meshed finite screens instead.
2. **Geometry.** `CBFM.Block(1).Polygons` reads one conductor from HBA_DualPolElement.3dt. `BlockArrayPositions` places translated copies in metres. `Ports` defines two local feed centres at heights 0.4475 and 0.4575 m. Keep feeds on the appropriate metal edges.
3. **Mesh.** `ResolutionBoundaryNodes` and `CellSize` are both 0.0423 m here. Check resolution near feeds and gaps after changing shape or frequency. Compare the same observable on a finer mesh.
4. **Basis.** `CBFM.Threshold = 25000` retains singular directions above the largest singular value divided by 25,000. Increase it to test enrichment. Hold the mesh fixed while testing basis sensitivity.
5. **Excitation.** `CBFM.ExcitationField.Vin = eye(2 * elementCount)` supplies independent unit-voltage drives. Retain the complete set when extracting the full port matrix. A single driven pattern is a different output.
6. **Execution.** RunPreProcessor builds the mesh and connectivity. RunEMSimulator assembles and solves the reduced system. RunPostProcessor generates the requested outputs. Keep the runner’s directory and path management intact.

For Vivaldi tiles, start with [CBFMethod.m](Projects/EMBRACE/CBFMethod.m). Inspect `VivaldiParam.W` (0.125 m), `H` (0.35 m), `Wsl` (0.0015 m) and the separate tile offsets. Use [MLCBFM.m](Projects/EMBRACE/MLCBFM.m) for second-level reduction. See [guide pages 3–7](docs/OpenCBFM-EM-Guide.pdf) for solver controls and pages 8–19 for expected results.

## Troubleshooting

- **Function not found.** Use `pwd` and `which first_array -all`. Start in the extracted root. Avoid adding the entire tree with genpath because multiple projects use EM_Main and some helpers have matching names.
- **Missing worker, MEX or compiler.** Check the MinGW-w64 add-on, rerun `mex -setup C++` and `CompileAll`. See guide page 20.
- **Unexpected impedance.** Confirm 150 MHz, seven sites, 0.8 m pitch, the original mesh and both polarizations. Check port order and distinguish magnitudes from complex differences.
- **Long solve.** Start with one named case. Calling verify_cbfm or export_cbfm_figures without arguments launches all seven. See [timings](validation/reproduction/timings.csv) and [memory settings](MANUAL.md).
