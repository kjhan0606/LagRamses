# Which dark matter particles reach the second QUMOND position?

Use the existing 256³ ΛCDM parent and the fixed [tag geometry](peak_origin9_2026-12-21.md).
Compare its CDM with the [wide zoom mask](peak_r2_zoom_2026-12-21.md).
No peak search or recentering enters this measurement. Use the centre
(15, 226, 88) and parent radii 0, 2, 4 and 12. Select whole parent
voxels by the distances of their centres, exactly as for gas. Classify
each CDM particle by its containing voxel at the time of measurement.
Trace its ID back to the undisplaced L8 lattice and count how many
of its 512 L11 descendants have the fine mask set. Separate complete,
partial and absent coverage. Measure the fractions of arrivals from
the origin sphere and of the original 7,153 tracers inside each aperture.
These are parent trajectories. Actual trajectories can change when the
zoom adds small-scale modes.

The input has no explicit particle IDs. The [initialization](../patch/lagRamses/init_part.f90)
assigns sequential IDs after MPI redistribution. Recreate the initial
particle table with the same binary, eight ranks, domain settings and
GRAFIC fields. Reject missing or duplicate IDs. Independently reconstruct
all positions from the three original displacement files, requiring
a bijection and a maximum error below one millionth of an L8 interval.
A different ordering of the particles in the snapshot is harmless.
A different assignment of IDs at initialization would invalidate the trace.

The initial calculation checks the geometry and makes no statement about
the evolved halo. An optional test against the rejected output 1795166
can exercise the reader only. It never establishes a scientific result.
The final comparison requires successful parent 1798809, its wide
energy check and matching initial files. Also reject displacements of
a quarter box or more as a gross mismatch. This last check alone cannot
detect a permutation among neighbouring particles.

Record each arriving ID and its initial lattice site and final voxel
within 12 grid intervals. This allows a subsequent lagMUSIC selection
to include individual sites outside the original sphere. Radius columns
are squared distances in periodic parent indices. The last column gives
the number of marked L11 children of the initial site. Use the CSV only
from the successful parent analysis.
