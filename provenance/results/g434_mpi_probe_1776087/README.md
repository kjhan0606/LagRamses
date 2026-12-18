# Global constant-source test across MPI decompositions

Grammar 1776087 used the [corrected binary](../g434_transport_probe_1776072/)
on the same 1,016 leaves with one and four MPI ranks. We aligned
each pair by spatial coordinates and level. All 12 runs took one
step. At both epochs the maximum difference between the exported
densities was zero for every pair. No snapshots or backups were saved.

| Initial field | Newtonian peak component | QUMOND peak component | Largest QUMOND component difference across decompositions |
|---|---:|---:|---:|
| Uniform | 0 | 0 | 0 |
| Cosine with amplitude 1e-8 | 2.296e-12 | 3.059e-8 | 9.581e-18 |
| Constant within each rank | 4.271e-10 | 4.534e-7 | 2.475e-21 |

The split case assigns one density to each rank's occupied leaves
from the measured initial partition. The four local ranges are zero,
while the global range is 2.861e-6. Both solvers give nonzero forces.
The QUMOND phantom density peaks at 0.003323 in code units.

After one step of bulk motion the initially uniform state has small
density variations. The Newtonian and QUMOND peak force components
are then 2.667e-20 and 3.395e-12 in code units. Agreement across
ranks does not guarantee preservation of the uniform state over time.
