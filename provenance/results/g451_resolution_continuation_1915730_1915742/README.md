# First G451 resolution comparison and continuation

The two ΛCDM runs use identical executable files. The level-13 QUMOND
build recompiles the initialization routine to distribute the refined
GRAFIC hierarchy before time evolution. Its parent build supplies the
level-12 executable. The [first-step replay](build_replay.json) verified
270 unchanged build entries, the same compile and link commands, and
the recorded source and binary digests. The evolution remap is
disabled in both QUMOND decks. The fine run logged the fresh-start
balance before its first evolution step.

Grammar comparison 1915730 replaces pending job 1915481. It waits
for the original L12 jobs 1914121 and 1914122 and L13 jobs 1915476
and 1915477. It checks the actual initial-field aliases, the build
provenance, and the paired HDF5 outputs at redshift 84.47. Twelve
provenance and resolution tests passed alongside the archived reader
checks.

Planner 1915742 depends on the verified resolution comparison. It
uses the actual L12 checkpoint sizes, rank memory measurements and
elapsed times to size two same-layout restarts to a common scale
factor of 0.01387312356273937. The target is the L13 continuation
epoch at redshift 71.08182. Seven restart tests passed, including
the two low-resolution branches. The archived restarts at this
initial scale factor reproduce the gas mass and tagged mass to the
recorded precision.

Before the L12 outputs are available, the measured reference intervals
give 10.85 hours for ΛCDM and 7.77 hours for QUMOND, with provisional
requests of 17 and 12 hours. The forecast is one HDF5 output per model,
for 27.96 GB together, and zero backups. The available space was
44.11 TB at the sizing check. The planner revises these estimates
from the paired outputs before submitting either integration. It
gives the L12 controls lower scheduling priority than the main
L13 sequence.
