# Project prompts

## Build an array from a prompt

**Metal only.** The electric field integral equation (EFIE) models perfect electric conductors (PEC) in free space. Some templates include a finite metal screen or an infinite PEC ground plane. Dielectric substrates, layered media, lossy materials and volumetric models are outside this solver's scope.

1. Give the ZIP to a coding agent with file access, or extract it and open the folder in the agent. The archive contains the context and examples. Bring your own agent.
2. Paste this prompt and change the layout or design question.

> Extract the CAESAR OpenCBFM ZIP and read AGENTS.md, START_HERE.md and docs/API.md. Build a new project in my_projects/L_array using five aligned crossed dipoles in an L, three per arm sharing a corner, at 0.90 m pitch and 150 MHz above infinite PEC. Make pitch editable. Compare corner and tip coupling for both polarizations. Check the full impedance matrix against direct MoM. Deliver runnable MATLAB, data, plots and a PDF with geometry, setup, versions, checks and limitations. Preserve the templates and identify anything you could not run.

3. Review the geometry and port order before interpreting results. A local MATLAB installation and compiled kernels are needed to solve. Without them the agent can prepare code and inspect saved results. See [the interface](../docs/API.md), [the interactive projects](../docs/index.html).

## Further design questions

Use the same archive instructions and deliverables with any of these briefs. These are proposed experiments.

- **Missing element.** Remove the north-east corner of the 0.90 m grid. Match the remaining sites by coordinates. Compare centre coupling before and after removal, including cross-polarization. Validate both matrices.
- **Pitch selection.** Sweep 0.85, 0.95 and 1.05 m in a 2 × 4 array. Minimize the largest off-diagonal coupling magnitude between like polarizations. Show the aperture cost and check the winning case with direct MoM.
- **Connected aperture.** Starting from the EMBRACE tile, design a smaller two-tile PEC test. Draw the shared metal edges and verify current continuity. Identify any missing geometry or feed assumptions before solving.

## Beyond crossed dipoles

## Two large aperture studies

Both use the EFIE at 150 MHz in free space above an infinite PEC ground plane. The examples apply a Gaussian voltage taper V = exp(−3(x²+y²)/a²) volts, where a is the maximum absolute site coordinate. All feed phases are zero. Current maps combine the unit-voltage solutions, with a single colour scale for the entire aperture.

- [289 rectangular loops](../docs/loops.pdf) · [driver](../examples/loops/run_loops.m) · [data](../examples/loops/data.mat). First solve nine loops at 1.50 m pitch. The relative impedance difference against direct MoM is 0.00000857%.
- [253 director stacks](../docs/directors.pdf) · [driver](../examples/directors/run_directors.m) · [data](../examples/directors/data.mat). First solve a five-site cross at 1.05 m pitch. The relative difference is 0.0130%. Two passive strips per site bring the total to 759 conductors.

Run check_release to repeat the comparisons and test the full port spaces from saved matrices. The two small-array errors quantify basis reduction for the specified meshes. The large models lack a full direct reference. Inspect the PDF checks before using the results.

Open docs/index.html and copy the project prompts. For a new investigation, vary the director height in 20 mm steps and compare centre impedance with the baseline. Validate each small variant against direct MoM before scaling up.
