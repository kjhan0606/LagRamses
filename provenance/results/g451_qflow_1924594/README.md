# Gas expansion in the G451 zoom and at the QUMOND parent peak

At redshift 39, gas near the density peak selected in the QUMOND
parent expanded at 25% and 57% of the Hubble rate. The respective
comoving radii were 0.195 and 0.391 Mpc/h. Near G451 the gas expanded
at 101.3% of the Hubble rate at both radii. Both sites are still
expanding at these scales. A growing density contrast can therefore
coexist with a growing proper radius.

[Figure in PDF](g451_qflow.pdf) · [Data](history.csv) · [Plotting code](plot.py)

![Gas expansion and density at the two fixed sites](g451_qflow.png)

The lines connect measurements at five outputs. Each column uses
its own vertical scale. The dotted lines mark expansion at the
Hubble rate and the mean gas density. The two curves for G451 nearly
coincide. The lower panels show density in units of the cosmic mean
at each output. These are gas measurements on a common grid.
The two locations have different native resolutions.

The first four steps use [density and expansion](../g451_expansion_1884603/)
and the [stored gravitational field](../g451_mode_forces_1884696/).
The last step uses [the measured redshift 39 output](../g451_pair_update_1923299/).
The gravity column for that output is blank. Run
`python3 -IB plot.py` with Matplotlib to reproduce the figure from
the archived tables. The script verifies their digests.

## Follow-up at redshift 29

At submission, the new [two-epoch job](submission.txt) was pending.
The new measurement tests whether contraction occurs anywhere in
the periodic box, whether it occurs at both radii at the same centre
and whether the peculiar gravitational acceleration is inward there.
It does not change the selection of G451 for the paired zoom.
The figure above contains no redshift 29 prediction.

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
