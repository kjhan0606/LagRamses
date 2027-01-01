# G451 resolution comparison at redshift 29

Grammar registrar 1917360 follows the verified L12 and L13 plans
from jobs 1916930 and 1917169. It uses the same G451 initial
hierarchy recorded in stage 1914681. The registrar requests a new
L12 pair only once the L13 sequence authorizes a redshift-29 pair.
If both L13 profiles already satisfy the low-acceleration
criterion at redshift 39, no redshift-29 L12 integration is needed.

The L12 runs keep their verified MPI layouts and the LLF flux
with sound-speed-limited slopes. The target expansion factor is
(1/30). A clock-scaled estimate from the earlier L12 planning
record gives 19.61 and 28.82 hours for ΛCDM and QUMOND, with
provisional requests of 30 and 44 hours. The live planner
recalculates time, memory, and storage from the preceding
checkpoints. Each interval writes one HDF5 snapshot per model
and no backups. An intermediate interval uses a common scale
factor if the target cannot be reached in one allocation.

After all four writers succeed, the comparison measures the
two models in each resolution's own stellar frames. It reports
how the QUMOND minus ΛCDM RAR difference changes with resolution
at proper radii with resolved rotation in all four outputs. The
L12 view truncates the L13 initial hierarchy, so this comparison
is sensitive to both the omitted small-scale perturbations and
the numerical resolution. It also measures the pre-existing
gas and force diagnostics.

Forty-three regression tests passed. A simulated scheduler
verified the handoff from the L13 decision, the shared
intermediate checkpoint, and the dependency on all four
writers. The fixture also checked that the earlier L13 stop
produces no later submission. The isolated production package
imported all 25 modules. The native scheduler accepted the
registrar with one CPU, 2 GiB of memory, and a ten-minute limit.
The registrar writes metadata only. Its registration does not
establish an evolved result at redshift 29.
