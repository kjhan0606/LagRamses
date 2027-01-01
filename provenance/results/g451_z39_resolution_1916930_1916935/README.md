# Matched G451 controls at redshift 39

The matched L12 pair uses initial conditions derived from the L13
hierarchy. After its two redshift-49 checkpoints are verified, the
continuation moves both models to a scale factor of 0.025. It uses
the same transition from HLLC to the local Lax–Friedrichs flux and
sound-speed-limited slopes as L13. The calculation keeps the eight
ΛCDM ranks and sixteen QUMOND ranks of the matched L12 controls.
Both executable files contain the sonic-limiter marker.

The [timing replay](budget.json) projects 15.19 hours for ΛCDM
and 25.35 hours for QUMOND. With the existing margin this
corresponds to requests of 23 and 39 hours. The QUMOND estimate
includes the completed LLF interval in job 1910324, scaled
from 64 MPI ranks at constant elapsed core time, as a lower
bound for planning. The live plan uses the measured clocks and
memory of the new redshift-49 runs. It schedules one HDF5 checkpoint
per model and zero backups for each interval. It can use a shared
intermediate scale factor when an interval exceeds the wall-time
budget. The timing replay estimates 27.88 GB for the pair and
requires 64.36 GB free under the existing allowance. GPFS reported
42.5 TB free at registration. The planner and writers check available
space again before launch.

Grammar [1916930](l12.job) follows the existing L12 registrar
1916557 to both redshift-49 writers. The separate comparison
registrar [1916935](compare.job) waits on 1916930 and the active
L13 planner 1916460. It follows the published plans to all four
redshift-39 writers. The comparison verifies that the transport
switch occurred at the same epoch at both resolutions. It then
measures the gas and tracer in common Lagrangian regions and
samples the centre-relative gravity on six spheres.

Thirty-four regression tests passed. The
[scheduler fixture](scheduler-fixture.json) verified the handoffs
through both resolutions and the dependency on the remaining
writers. The earlier verified QUMOND checkpoint at redshift 39
had zero stars and largely followed the Hubble flow. The new
registered jobs await their prerequisites.
