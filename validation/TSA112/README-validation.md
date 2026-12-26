# OpenCBFM • TSA112 numerical record

The example uses a reconstructed 8 × 7 dual-polarized PEC array at 1 GHz. Its direct voltage gaps use 50 ohm reference impedances. The finite ground and antenna sheets are interconnected. The original doctoral research on EMBRACE and LOFAR was carried out at ASTRON, the Netherlands Institute for Radio Astronomy.

## Review without solving

Extract the archive. Run showTSA112.m in MATLAB to display the normalized surface current and scattering magnitude and phase for both polarizations. The x-oriented ports are numbered 1 through 56, with x increasing first. Port 29 is at column 5 and row 4. Orthogonally oriented ports are numbered 57 through 112. The scope is a numerical example inspired by Fig. 9(b), (d) and (f) in *Analysis of Large Microstrip-Fed Tapered Slot Antenna Arrays by Combining Electrodynamic and Quasi-Static Field Models*. The gap results are not directly comparable with the paper's connector-plane data.

- TSA112-results.mat contains the full complex 112 × 112 Z and S matrices, loaded terminal currents and voltages, the actual mesh and complex surface current sampled at each triangle centroid. XYZ coordinates are in metres, voltages are peak volts, currents are peak amperes, and sheet currents are in A/m.
- TSA112-Port29.csv gives both row 29 and column 29. The plotted quantity is the row, including reflection. The column describes the outgoing waves when only port 29 has an incident wave.
- TSA112-run.log records the fresh solve. The main benchmarks.csv file gives the elapsed time. The solver built all supports in one run with the RAM cache. The log omits the local output path.
- TSA112-Checks.json contains the numerical checks. The coverage counts give the number of RWGs occurring in zero through four basis supports. The far-field check uses two angular resolutions and seven quadrature points per triangle.
- The transfer directory holds a small fixed reference produced by the standalone worker. Its Z1.mat file contains a 334 × 334 sample. The RAM solver does not create this file. Run checkTransfer(root) from this directory, with the path to the compiled OpenCBFM source root, to repeat the transfer test.

## Interpretation

The drive uses a 1 V peak incident wave with the remaining 111 ports matched. The net input power is the incident power less all outgoing waves, including those at the orthogonal ports. The check against integrated radiation uses the piecewise-linear RWG current. The source package includes checkTSA112Power for a complete run folder.

The in-memory path uses exact pair integration at the chosen quadrature order, without adaptive cross approximation. CBF reduction and spatial discretization remain approximations. The checks test consistency within the model. They do not establish mesh convergence, full-MoM agreement or measured accuracy.
