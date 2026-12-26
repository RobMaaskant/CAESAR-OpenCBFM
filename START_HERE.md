# Start here

1. Unzip the complete repository to a writable local folder. Keep the directory layout intact. Open [the interactive webpage](docs/index.html) from disk in a browser. GitHub's file viewer displays the HTML source.
2. Open that same folder in MATLAB. Run `check_release` for component tests and saved-result checks. The 1,536-port eigenvalue and singular-value calculations may take a little time.
3. For fresh simulations install the MATLAB Support for MinGW-w64 C/C++ Compiler add-on on 64-bit Windows. Select MinGW with `mex -setup C++` if needed. Run `check_release(true)` to build and solve a first array.

## Try a new problem

Open the folder in your coding agent and paste this request.

> Read AGENTS.md and MANUAL.md. Find the strongest coupling between unlike polarizations in the seven-site 150 MHz example. Explain the port order from the project source. Compare with direct MoM using the same port order and report complex impedance and absolute error. Give me a MATLAB script and a PDF with the geometry, assumptions, checks, versions and limitations. Use saved matrices first.

The agent needs local access to MATLAB to execute MATLAB code. Record any unexecuted steps. Check that the input geometry and excitation match your question before accepting a result.

## Choose a run

After compiling, run one case from the repository root.

```matlab
folder = run_cbfm('HBA_CBFM', false, 7);   % two feeds per site
check_port_passivity(folder)
```

Pass `true` as the second argument to display plots. Results are written to `runs/`. For a new geometry, work on a copy and retain the reference files. See [the manual](MANUAL.md) for all seven examples, memory settings and station checkpoint reuse.

Avoid adding the entire repository with `genpath`. Standalone validation helpers share names with project functions. Calling `verify_cbfm` or `export_cbfm_figures` without arguments starts all seven simulations. Check [fresh and archived timings](validation/reproduction/README.md) before starting long jobs.
