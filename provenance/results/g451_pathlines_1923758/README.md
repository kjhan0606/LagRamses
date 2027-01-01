# Gas transport between paired G451 outputs

An increase of mass in a fixed comoving cell has two possible contributions.
The gas can become denser relative to the cosmic mean, or gas with a higher
density can enter the cell. The [fixed volumes](../g451_proper_density_1923664/)
do not distinguish these contributions. We use the saved velocity fields to
estimate where the gas in each final cell came from.

## Estimator

Let D denote the gas density divided by the cosmic mean baryon density.
For a comoving coordinate in units of a level-12 cell, the derivative of
position with respect to ln a is the peculiar velocity divided by H times
the proper cell width. The [calculation](../../tools/g451_pathlines.py)
integrates this velocity backwards with Heun's method once over the full
interval and again in two half steps. It interpolates the two rates
linearly in ln a and trilinearly in space. The gas in finer cells contributes
its total mass and momentum to the corresponding level-12 volume.

We compare ln D at the destination with two evaluations at the earlier
epoch. One uses the same coordinates, and the other uses the inferred
origin. We check the second change against the integral along the path of
minus the divergence of the peculiar velocity divided by H, with spatial
derivatives taken in proper units. A change in ln D must exceed three
times the change in ln a for the physical density to rise.

We count a reversal of sign between the fixed and moving estimates as
supported when both time subdivisions and both divergence integrals give
the same nonzero sign for the moving estimate. The two steps test the
integration of the interpolated velocity field. They cannot recover
unobserved time variation between outputs. The continuity residual also
includes the effects of cell averaging, spatial derivatives and transport
by the hydrodynamics solver. Both checks use the same fluid data.

## Sample

We require complete level-12 coverage of a parent in both models at
both times and valid interpolation samples along both reconstructed
paths. We match final positions, without assuming that the gas at the
two destinations had a common origin. No persistent particle labels
enter the estimate. The volume fractions refer only to the resulting
sample in the region selected by the collisionless parent.

## Redshift 58.83 to 48.98

Grammar job 1923758 used the [pinned implementation](revision.txt).
The [results](paths.json) cover 7,271,739 common destinations out of
7,812,225 centres with neighbours for the divergence calculation.
The medians of the reconstructed displacements are 3.00 level-12 cells
in ΛCDM and 2.16 in QUMOND. None is shorter than one cell. Coverage
at discrete interpolation points does not guarantee coverage of every
point between them.

| Quantity on the common sample | ΛCDM | QUMOND |
| --- | ---: | ---: |
| Fraction with D increasing at fixed position | 52.49% | 0% |
| Fraction with D increasing along a reconstructed path | 59.39% | 0% |
| Opposite signs by the two estimates | 33.59% | 0% |
| Opposite signs supported by both continuity estimates | 27.98% | 0% |
| Largest final to initial physical density ratio along a path | 0.731 | 0.582 |
| RMS change in ln D along a path | 0.03039 | 0.002404 |
| RMS difference from the integrated convergence | 0.00617 | 0.0000728 |
| RMS difference between one and two integration steps | 0.000102 | 1.11 × 10⁻¹⁰ |

The ΛCDM sign reversals include 1,472,246 destinations with a decrease
at fixed position and an increase along the path, and 970,164 with
the converse. The two subdivisions and both divergence integrals support
the direction along the path for 2,034,285 of the 2,442,410 reversals.
This count measures internal agreement. It is not a confidence bound.
The RMS continuity residual reaches 20.3% of the RMS change along the
path in ΛCDM and 3.03% in QUMOND. The residual exceeds the effect of
halving the path integration step in both cases. Neither estimator found
a rise in physical density along a path. These results do not follow
individual particles or isolate the effect of changing gravity alone.

The [independent checks](verified.txt) use the earlier mass table to
bound how many fixed positions can gain gas in the smaller sample.
To repeat these checks here, run
`python3 -IsB verify.py paths.json ../g451_proper_density_1923664/densities.json`.

## Redshift 48.98 to 39

Grammar job 1923766 uses the same revision with the argument z39.
Submission requires the verified output of job 1923299 through the
Slurm dependency afterok:1923299. No measurement at redshift 39
enters the table above.
