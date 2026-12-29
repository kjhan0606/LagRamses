# Refinement beyond the initial mesh in G451

No tagged level 12 cell reaches the mass threshold for level 13 in
the three outputs tested. The closest ΛCDM cell includes a large
contribution from cold dark matter. An identical star formation
prescription does not enforce equal spatial resolution as gas
collapses in the two cosmologies.

## First refinement beyond the initial grid

We selected leaf cells on level 12 where tagged gas supplies more
than half the mass. Each row reports the maximum of the combined
criterion over the selected cells. The two contributions refer to
the same cell. The gas term is the gas mass divided by the initial
mean baryon mass per level 12 cell, 4,597.17 solar masses. Each
eligible CDM particle supplies one count spread over a cloud of
eight cells by cloud-in-cell interpolation. A count is not a particle
mass in baryon units. The sum must reach eight.

| Model | z | Tagged level 12 cells | Gas term | CDM count | Sum | Fraction of threshold |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | 58.832 | 30,822,089 | 1.65096 | 4.29410 | 5.94506 | 0.74313 |
| QUMOND | 58.832 | 30,860,897 | 0.99918 | 0 | 0.99918 | 0.12490 |
| QUMOND | 48.982 | 30,893,050 | 0.99772 | 0 | 0.99772 | 0.12472 |

In ΛCDM the largest gas term alone is 1.92337 at a different cell.
The [mass cut](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/rho_fine.kjhan.f90#L1412-L1456)
selects 32,763,848 of 51,043,042 particles. We integrate the CIC
weights only over occupied level 12 cells. The sum of 32,582,127.07
counts omits weights outside the mesh. No renormalization was applied.
QUMOND has no CDM particles. The separate advected initial level in
slot 18 reaches 12 to roundoff in both QUMOND snapshots, below the
threshold of 12.5 for further refinement. Slot 19 holds the target
mass density in QUMOND. Slot 18 serves that purpose in ΛCDM.

## Path to star formation

The [cooling restriction](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/flag_utils.kjhan.f90#L523-L555)
permits ordinary refinement on parent levels 12 and 13 at the two
epochs. On parent levels 14 to 19 the enabled early gas branch
allows tagged gas to refine at a mass of 36,777.39 solar masses per
cell. The requirement applies to a parent cell. For example, at
z = 58.832 a level 19 cell spans 1.181 proper pc and needs a hydrogen
number density of 691,693 per cubic cm to trigger the gas branch.
A child at level 20 needs 919.4 solar masses of gas to sample one
stellar event under the [mass conversion limit](../g451_birth_conditions_1860574/).
Neither density is a universal threshold. Cell volumes evolve with
the expansion factor. Neighbour flags and mesh buffering can also
supply children. The [density census](../g451_sf_coverage_1884299/)
already shows that neither model reaches the stellar density cut.

## Scope and reproduction

The [analysis](../../tools/g451_refine.py) uses the saved gas, actual
particle positions and effective namelists. The deposited counts
estimate the instantaneous mass criterion. They do not reconstruct
the particle tree, the timing of the last refinement pass or the
actual flags before mesh buffering. No level 12 cell had children.
The measurements do not predict a redshift for first stars or
separate the force law from the effects of the initial density field.

Grammar job 1894185 ran for 95 seconds with one CPU. The script
checked the binary hashes, the three checkpoints and the previous
density census. A direct summation test checked interpolation across
the periodic boundary and on a partial mesh. The [results](refine.json)
include the thresholds on every parent level. The input references
are in the [batch script](job.sbatch) at revision
38ca09c97a528866754a3d4ebd6f55a371f333ba.
Verify the archive with `sha256sum --strict -c artifacts.sha256`.
No evolution, new simulation dumps or configuration changes occurred.
