OpenCBFM | Seven electromagnetic examples

Acknowledgement
The LOFAR and EMBRACE examples build on doctoral research conducted at ASTRON,
the Netherlands Institute for Radio Astronomy.

In MATLAB, set the current folder to this extracted directory and run
    check_validation
The script checks the saved arrays and reproduces the numerical comparisons
without starting a simulation. Run check_vivaldi for the angular error plot.
For a fresh solve, compile in the parent OpenCBFM folder and run
    folder = run_cbfm('MLCBFM', false);
Then return to this validation directory and run check_vivaldi(folder).

Interconnected slots at 1 GHz
Run check_tsa112 to check the 112-port results and display both figures.
The TSA112 folder includes the full S and Z matrices, complex surface currents,
port-29 data, a run log and a standalone viewer. The 50 ohm reference
planes are at the voltage gaps. There is no transmission-line transformation.
See TSA112/README-validation.md for details and the native comparison.

EMBRACE at 1 GHz
The single-level CBFMethod case retains 105 modes. The two-level MLCBFM
case uses 875 first-level functions and retains 532. multilevel_Z.mat
contains the MATLAB Z, E and modes. VivaldiReference.mat contains the
same-mesh full MoM reference (ref), the single-level MATLAB case (105),
the independent 875-mode projection (875) and the independent 532-mode
prediction (pred). The independent calculation uses the OpenMoM EFIE kernel.
Each E contains 19 polar angles from 0 to 90 degrees, 72 azimuths from 0 to
355 degrees, three components and 21 unit-voltage excitations. Z is in ohms.
Errors compare complex arrays using norms. Weighting uses sin(theta) with
trapezoidal endpoints. plots/MLCBFM files use the saved 532-mode MATLAB data.

LOFAR at 170 MHz
lofar_Z.mat contains the new 1536 by 1536 port impedance matrix in ohms.
The 48 finite screens and 768 dual-polarized elements use 683904 RWGs.
The station retains 10752 real basis directions. Drive odd ports 1 to 31
in phase at 1 V peak and set all other voltages to zero for the current CSV.
The total power is 29.892286 mW. The full Hermitian power form is positive
definite. Its minimum eigenvalue is 60.133561 ohms. The result is a
single-frequency passivity check. No full station MoM reference is available.

Run check_lofar to reproduce the passivity tests, or check_lofar(folder)
to check a new station run. diagnostics/legacyDirections.mat holds the old
spectrum, four orthonormal negative current directions U and their voltages.
diagnostics/projection.mat retains the 96-port experiment on tiles 1, 2, 5.
A3 and A6 are the two reduced operators, V the projected excitations and T
the old complex basis expressed in the new real basis. The 45 overlapping
interactions are unchanged. The other 747 use inverse ACA tolerances 1000
and 1000000. The comparison uses the original solver sign convention.
The 15.85 percent relative Frobenius change in station Z is a comparison
with the superseded matrix. It is not a measured error against full MoM.

Basis sensitivity of the 48-tile station
Run check_convergence to compare five projections at fixed mesh and ACA
settings. The calculation regenerates the nine local tapered snapshot
families with OpenMoM and uses a nested real QR basis for their retained
singular vectors. The native block worker evaluates 19,917 distinct
interactions once at the largest rank. Smaller problems use subblocks
of this projection. Python and OpenBLAS assemble and solve the systems.
The 10,752-mode reconstruction is cross-checked against the MATLAB run.
The study varies only the truncation within this excitation family.

In LOFAR-convergence.csv, threshold is the inverse relative SVD cutoff.
The last level retains all available local snapshots. Z uses Frobenius
norms and I uses the Euclidean norm for the 16-port drive above. Columns
ending in vs_largest_pct use the richest model as denominator. Step
columns use the preceding row. Power changes are absolute percentages.
A zero in the reference row is an identity, not an accuracy estimate.

diagnostics/convergence.mat contains the full driven currents, voltage,
eigenvalue spectra of H, scattering maxima, local ranks, and six columns
of each Z (indices in ports, concatenated in threshold order). GramZ(i,j)
is the complex inner product of all entries of Zi and Zj. It reproduces
the full matrix norms and distances without storing five dense matrices.
Only the standard MATLAB model includes the entire Z in this archive.
check_convergence verifies consistency and the MATLAB reference columns.
The other spectra and singular values are recorded results.

To solve each size independently in MATLAB, use a working copy. In
Projects/LOFAR/HBA48Tiles.m set CBFM.Threshold to 50, 100, 200, 400 or
1000. Leave RealBasis true and SetTolACA at 1e6. From the root run
    folder = run_cbfm('HBA48Tiles', false, [], false);
    a = load(fullfile(folder,'EM_Output','EngineDataFreqNo1.mat'),'Zant');
    r = check_port_passivity(a.Zant);
Restore the default threshold of 100 afterwards. Each run starts fresh.
Plan for several hours and substantial RAM. At 19,200 modes one dense
complex double matrix alone takes about 5.5 GiB.

Benchmark scope
benchmarks.csv reports one fresh MATLAB run per example. The perturbed
array was timed again after enabling shared transfer in both directions.
That trial (429.687 s) replaces the earlier timing (760.835 s) that
used file pages for reduced blocks. Port Z and reduced transmit currents
matched exactly in MATLAB. Other system load was uncontrolled. All other timings use
the same solver paths as the earlier RAM series. Single samples provide
no estimate of timing variability. See page 23 of the guide.
The file counts include Z1.mat, Upper*.mat, Lower*.mat,
ZMoMReduced1_*.mat and YMoM_Block*.mat in EM_Output/Temp at exit.
They do not measure total disk activity. The seven-site reference,
projection diagnostics and convergence study are outside the timings.

diagnostics/twoPass.mat contains an independent reassembly of the
perturbed array using the native shared buffer. Z and I are its port
impedance and reduced current matrices. referenceZ and referenceI are
the MATLAB solution using file pages for both directions. The saved
perturbed_Z.mat is the fresh MATLAB solve using the shared buffer.

After compiling in the parent folder, run these additional tests here
    root = fileparts(pwd);
    check_buffer(root);
    addpath(fullfile(pwd,'TSA112','transfer'));
    checkTransfer(root);
The first compares a scanned shared-memory transfer against file pages.
The second compares the cached PEC kernel against a native block sample.

Fresh comparison, 26 December 2026
All seven cases passed in 56 minutes 42 seconds of solver time. See
reproduction/README.md, reproduction/timings.csv and reproduction/differences.csv.
The original benchmarks.csv, metrics.json and guide retain the R2 observations.
