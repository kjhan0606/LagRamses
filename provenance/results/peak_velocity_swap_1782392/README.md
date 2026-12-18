# Velocity-only exchange at z = 99

Grammar job 1782392 checked 70 GRAFIC fields under
/gpfs/kjhan/RAR_QUMOND/analysis/peak_velocity_swap_1782392.
At each level from 8 to 14, the three peculiar velocity payloads in
km/s come from the calibrated LCDM baryon fields in 1781289. The headers,
density, passive fields, composition and refinement maps come from the
baryon-only branch 1781562. Both use the same registered grid. The mask
counts and marked masses match the unmodified baryonic inputs exactly.
The 1.2 GiB input directory remains on GPFS. No evolution took place.

No bulk velocity was removed. In the marked L14 cells, the density-weighted
mean velocity changes from (1.311, -0.461, -2.080) to
(23.381, -18.689, -5.489) km/s. These grid means overlap between levels.
Do not sum levels to estimate the momentum of the AMR leaves. A uniform
velocity cancels in spatial increments, but advection across the mesh
can still affect subsequent Eulerian measurements.

The intended comparison holds the same velocity field within each
Newtonian-baryon and QUMOND pair. Subtract the original paired response
from the exchanged paired response on the same leaf selection and epoch.
An initial-step check must verify the leaf inventory, thermal state,
momentum, clock and unchanged initial force within each gravity branch
before interpreting evolution. Exchanging velocity alone breaks the
physical transfer relation to the density and is a diagnostic.
