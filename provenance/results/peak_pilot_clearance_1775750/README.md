# Initial CDM coverage of the two l_PP apertures

Grammar 1775750 used the paired [L13 hierarchy](../peak_pilot_l13_1775518/)
and the displacement convention of the slab reader in
patch/lagRamses/init_part.f90. We selected the same unions of parent
voxels as in the gas transport calculation. At z = 99 we displaced each
initial CDM centre and tested the eight cloud-in-cell vertices against
the raw finest mask, including any vertices of zero weight. Clearance
counts complete extra layers in the maximum norm, including diagonals.

| Radius (comoving Mpc/h) | Parent voxels | CDM centres | Largest axial shift (cells) | Minimum spare layers |
|---|---:|---:|---:|---:|
| 0.78125 | 33 | 1,081,344 | 5.39 | 61 |
| 1.56250 | 257 | 8,421,376 | 6.88 | 24 |

Both apertures had zero centre and vertex misses. At every coarser
level we enlarged the candidate region by the maximum absolute
displacement along each axis plus one cell, then checked all unmarked
cell centres inside it. None entered either aperture. This test assumes
the raw refinement marks are honoured and allows extra subdivision.
It tests incoming centres only. It does not bound the force from exterior
mass or predict contamination after nonlinear evolution.

The counts refer to the selected initial volumes. An evolved galaxy
requires a new membership measurement. The counts give no lower
bound on star particles. Verify artifacts.sha256 here.

Grammar 1775743 uses the same parent and a compact L14 radius of three
parent cells instead of six. The inner 33 voxels fit geometrically.
Jobs 1775757 and 1775762 require successful generation and will measure
gas transport and displaced particle coverage, respectively. The
changed patch geometry may affect the short waves even with unchanged
seed numbers. Compare each gravity pair using its own common realization.
