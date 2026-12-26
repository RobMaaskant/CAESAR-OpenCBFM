# Contributing to the private review

Use a branch for one change. Describe the electromagnetic problem, assumptions, expected improvement and the smallest case that demonstrates it. Include a reproducible MATLAB command and the outcome of the relevant checks in [VALIDATION.md](VALIDATION.md).

Keep original inputs and archived references intact. Explain the origin and redistribution status of any new geometry or reference data. Preserve required notices. Exclude binaries, run folders, personal paths and temporary output. Use four spaces, MISS_HIT with the supplied configuration and clang-format for native code.

For a website change, regenerate the station data with `python tools/station.py` when needed. Open `docs/index.html` from the repository root in a browser and inspect the plots on both wide and narrow screens. Keep the validation directory beside docs. The private page loads its assets locally.

Do not publish the review, enable Pages, create public mirrors or issue a DOI.
