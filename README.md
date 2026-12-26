# CAESAR OpenCBFM

**Model large antenna arrays with fewer unknowns.** OpenCBFM is a MATLAB implementation of the characteristic basis function method for perfectly conducting structures. It uses the OpenMoM electric field integral equation kernel, native block assembly and single- or multilevel reduction.

**Private review** · [Get started](START_HERE.md) · [Solver manual](MANUAL.md) · [23-page electromagnetic guide](docs/OpenCBFM-EM-Guide.pdf) · [Validation](VALIDATION.md)

**All seven simulations passed in 56 min 42 s of solver time.** All six port impedance matrices matched exactly. The largest relative difference was 1.19 × 10⁻¹⁶ in the station’s summed accepted power.

Dell Pro 14 Plus PB14250 · Intel Core Ultra 7 255U (12 cores, 14 logical processors) · 32 GB RAM<br>
Windows 11 Education x64 (build 26300) · MATLAB R2026b Update 1 · MinGW-w64

[Validation summary (PDF)](docs/OpenCBFM-Validation.pdf) · [Full comparison](validation/reproduction/README.md) · [Timings (CSV)](validation/reproduction/timings.csv)

![Current distribution on the connected 112-port tapered-slot array](validation/plots/TSA112_current.png)

## Start with a question

> How far can I reduce a seven-tile array before the radiation pattern changes? Compare the field and impedance errors with direct MoM. Give me the code, the plots and a short report explaining the worst excitation.

Download the repository ZIP, extract it and **open `docs/index.html` in a browser**. Explore the currents of a radio telescope station, choose a prompt and inspect the underlying figures. Open the extracted folder in a coding agent, ask it to read [AGENTS.md](AGENTS.md) and paste your prompt. You can also use MATLAB directly.

```matlab
check_release          % component tests and all seven saved examples
check_release(true)    % also rebuild, test native transfers and solve seven sites
```

The native build targets 64-bit Windows. The tested configuration uses MATLAB R2026b Update 1 and the MATLAB MinGW-w64 compiler add-on. The saved-data checks require MATLAB only.

## What changes when you reduce the basis?

| Case | Question | Evidence |
|---|---|---|
| SquarePlate | Do coefficient errors predict local errors? | [Centre cuts](validation/plots/SquarePlate_cuts.png) |
| HBA_CBFM | How do edge and centre elements differ? | [Pattern cuts](validation/plots/HBA_CBFM_patterns.png) |
| CBFMethod | What does one reduction level retain? | [Vivaldi currents](validation/plots/CBFMethod_current.png) |
| MLCBFM | What survives a second reduction? | [Direct MoM comparison](validation/EMBRACE-comparison.csv) |
| PerturbedInfArray | How well do finite images reproduce active impedance? | [Impedance](validation/plots/PerturbedInfArray_Z.png) |
| HBA48Tiles | How sensitive is the station to basis size? | [Five basis sizes](validation/LOFAR-convergence.csv) |
| TSA112 | Which gap ports couple? | [Coupling maps](validation/plots/TSA112_coupling.png) |

The station has 768 dual-polarized antennas, 1,536 ports and finite ground screens. Its 10,752-mode solution passes the port passivity check at 170 MHz. The impedance matrix differs by 4.74% from the 19,200-mode result on the same mesh. A direct full-station comparison remains open.

## Develop and cite

Read [the contribution guide](CONTRIBUTING.md) and [citation metadata](CITATION.cff). Cite the exact commit used for a study. The proposed release terms cover original [software under MIT](LICENSE) and [educational material under CC BY 4.0](LICENSE-DOCUMENTATION). Preserve the [OpenMoM notice](src/buildmomblock/OpenMoM-LICENSE.txt) and [research acknowledgement](ACKNOWLEDGEMENTS.txt). Third-party rights remain with their holders.

The LOFAR and EMBRACE examples build on doctoral research conducted at ASTRON, the Netherlands Institute for Radio Astronomy.
