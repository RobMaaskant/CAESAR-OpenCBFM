# Working with CAESAR OpenCBFM


## Validate a small array first

For every new element or layout, solve a small representative array with both CBFM and direct MoM. Match the metal mesh, excitation, feed order, ground, frequency and solver parameters. Choose tolerances for the requested observables before scaling up. Compare complex matrices in relative Frobenius norm and give the largest absolute difference in ohms. Check fields directly when claiming field accuracy.

Repeat the passivity and reciprocity checks on the full array. A small-array comparison cannot bound full-array error. Investigate failed checks before using the result. Test mesh refinement and basis sensitivity separately for design decisions.

## Start a new project

Read docs/API.md and prompts/README.md. Check the request against the metal-only PEC EFIE scope before coding. Explain incompatible material or feed assumptions and obtain agreement before simplifying physics. Create my_projects/<name>/ with a parameterized driver and a short run guide. Use examples/ as worked demonstrations. Preserve Projects/ as templates. Distinguish voltage-drive currents from impedance columns. Validate geometry and ports before solving. Compare with direct MoM for small translated layouts and report convergence limitations. Deliver source, numerical data, figures and a PDF with the request, setup, checks, actual software and model versions if available, and unresolved limitations. Mark unexecuted steps explicitly.

Read START_HERE.md, MANUAL.md and VALIDATION.md. Work locally and respect the user's sharing instructions. Avoid uploading code, arrays or reports to other services.

## Trace the numerical path

- Start at run_cbfm.m. Resolve the requested case under Projects/. Follow the geometry, block ownership, translations, port indices, units and frequency through src/matlab/.
- Inspect src/matlab/Engine/CBFM/ for basis construction. The native kernel under src/buildmomblock/ supplies PEC EFIE interactions. Preserve sign, transpose and normalization conventions. Check shared edges and junctions before reusing a repeated block.
- Keep solver changes separate from new projects. Retain the supplied inputs, saved validation data, figures and notices. Write new results under runs/. Document any change to the mesh, feed model, truncation, ACA tolerance or symmetry assumptions.
- Use four spaces, descriptive identifiers and comments about physics or numerical choices. Follow miss_hit.cfg and .clang-format. Omit personal histories, machine paths and names in code. Preserve scholarly citations and license notices.

## Test and report

Run check_release first. For native edits rebuild and run check_release(true). Select a targeted solve for changed physics. Ask before running the full suite or resuming a costly station job. Compare the actual affected observable with a reference and state the norm, reference denominator and units. Include basis or mesh sensitivity where relevant. Check port passivity and power balance for driven arrays. Respect the scope of each reference in VALIDATION.md.

Deliver the runnable driver, source changes, input parameters, commands, plots with labels and a short PDF when requested. Record the actual agent/model if known, MATLAB version, compiler, machine, revision, runtime and limitations. Identify saved versus newly computed results. Never invent measurements, software versions or successful checks.
