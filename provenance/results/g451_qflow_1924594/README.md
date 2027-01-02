# Gas contracts around the QUMOND parent peak while G451 expands

At redshift 39 the gas expanded around both positions. At redshift 29
the gas around the peak selected in the QUMOND parent contracted at
both radii. Gas around G451 continued to expand about 3% faster than
the background. The table gives the instantaneous expansion rate D
in units of H at two fixed comoving radii.

| Position | Radius (comoving Mpc/h) | D at z = 39 | D at z = 29 | Density / mean at z = 29 |
| --- | ---: | ---: | ---: | ---: |
| G451 | 0.195 | 1.013 | 1.030 | 0.972 |
| G451 | 0.391 | 1.013 | 1.031 | 0.972 |
| QUMOND peak | 0.195 | 0.253 | −1.009 | 3.063 |
| QUMOND peak | 0.391 | 0.570 | −0.222 | 1.995 |

[PDF](g451_qflow.pdf) · [Measurements](history.csv) · [Plot](plot.py)

![Gas motion and density over six outputs](g451_qflow.png)

The lines connect six outputs. The two columns use different vertical
scales. Dotted lines mark the Hubble rate and the mean density.
The solid horizontal line marks zero expansion. The first four
outputs use [gas measurements](../g451_expansion_1884603/) and
[stored accelerations](../g451_mode_forces_1884696/). The last two
come from the [completed analysis](flow.json).

At redshift 39 no sphere contracted at either radius. At redshift 29
the smaller spheres contracted at 272 grid positions and the larger
ones at 65. At all 65 positions the gas contracted and peculiar gravity
acted inward on both scales. All 65 centres lie outside the 2,015
G451 cells. The spheres overlap. These counts cannot be interpreted
as a number of galaxies. The external peak also has coarser native
resolution. Contraction on these scales does not establish that a
bound object or rotating disc has formed.

Run `python3 -IsB verify.py` to check the [results](verified.txt) and
`python3 -IsB plot.py` to reproduce the figure.

## Observations and method

The [first site](../g451_region_history_1860287/) is the rounded centroid
of the 2,015 cells traced from the G451 halo in the collisionless ΛCDM
parent at redshift zero. The [second](../g451_expansion_1884603/) is the
density maximum in a uniform QUMOND parent near redshift 49. Its
coordinates fall outside the refined G451 target. Both sites were fixed
before this measurement. Their selection favours different initial
conditions. Both measurements here use **the same QUMOND simulation**.

We sum the gas mass, momentum and force on the gas in each base cell.
Dividing the latter two by the mass gives the peculiar velocity and
peculiar gravitational acceleration. Across the periodic box we place
spheres of two and four base grid spacings around each cell centre.
The radii are 0.1953125 and 0.390625 comoving Mpc/h. The two spheres
contain 33 and 257 cell centres. Each aperture overlaps many others.
The number of centres measures spatial extent on this grid. It cannot
be used to count independent objects.

Let **r** be the proper position relative to the gas centre of mass
in a sphere. Subtract the mass-weighted means of peculiar velocity
**u** and peculiar acceleration **g**. We measure

    D = 1 + Σ m (r · u) / [H Σ m |r|²]
    C = −Σ m (r · g) / [H² Σ m |r|²]

The rms proper radius of the gas present in the aperture grows at
the Hubble rate when D = 1. For 0 < D < 1 the gas still expands.
A negative D indicates instantaneous contraction. Positive C means
that peculiar gravity acts inward on average. It omits homogeneous
deceleration, pressure and other stresses. A positive value alone
does not imply collapse. Comparing a fixed coordinate across epochs
allows the gas in the sphere to change.

For the counts we classify the **centre** by membership in the 2,015
original cells. Spheres centred inside this region can extend beyond it.
A joint count requires both radii to pass the indicated inequalities at
one position. The code also reports individual counts for each radius.
The word `slower` includes every value below 1, including contraction.

## Reproduction

[Grammar job 1924594](admitted.txt) reads the two snapshots from
[1910324](../g451_z39_validation_1910324/) and
[1913546](../g451_z29_q_1913546/). The [script](../../tools/g451_qflow.sbatch)
checks their original hashes and verifies the restart lineage. Each
snapshot must carry a QUMOND field at its own step. The
[analysis](../../tools/g451_qflow.py) evaluates the moments by periodic
convolution. Direct sums at the two fixed positions, the extrema
and both corners check the normalization and boundary handling.
A second check uses the [earlier measurements](../g451_pair_update_1923299/)
at redshift 39. The [tests](isolated.txt) cover non-uniform masses,
rotation, uniform boosts, constant gravity, expansion, contraction and
the strict sign cuts.

## Scheduling

On 2 January 2027 we [added the debug partition](partitions.txt)
to the eligible Grammar partitions for this 20-minute analysis.
Slurm kept the original job ID, resources, time limit and nice value.
The script reads existing data and writes no simulation snapshots.
