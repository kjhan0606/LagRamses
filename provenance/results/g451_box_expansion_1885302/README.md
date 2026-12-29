# Gas expansion across the G451 volume

At redshift 58.83 the QUMOND peak has the slowest fractional expansion
of any four-cell sphere in the QUMOND volume. Group 451 lies near the
slow end of the distribution in ΛCDM and near the fast end in QUMOND.
The two positions in the [earlier comparison](../g451_expansion_1884603/)
therefore sample different parts of each distribution.

## How much depends on the choice of position?

We placed a sphere at every cell centre on the periodic 256³ grid.
Each sphere contains 257 centres within a comoving radius of
0.390625 Mpc/h. We measured the instantaneous fractional rate of change
of the rms proper radius of the gas, divided by the Hubble rate in
the corresponding model. We denote the ratio by D. A value below one
means slower expansion than the background. Physical contraction
requires a negative value.

| Fixed centre at redshift 58.83 | D in ΛCDM | Centres with lower D in ΛCDM | D in QUMOND | Centres with lower D in QUMOND |
| --- | ---: | ---: | ---: | ---: |
| Group 451 | 0.944745 | 313,381 (1.87%) | 1.003143 | 13,741,252 (81.90%) |
| QUMOND peak | 1.006090 | 9,816,331 | 0.928388 | 0 |

We also selected the densest sphere at redshift 99 separately in the
two initial gas grids. At redshift 58.83, the initial ΛCDM centre
gives D = 0.86513 in ΛCDM and 0.99510 in QUMOND. The initial QUMOND
centre gives 1.02416 and 0.93763, respectively. Selection using only
the initial gas also reverses the ordering. Both centres differ from
the positions in the table.

## Volume fractions and spatial correlations

The fourth column counts positions where exactly one model gives D < 1.
The last column gives the volume-weighted Pearson correlation of the
two D maps. We used all 16,777,216 centres at each epoch.

| Redshift | Minimum D in ΛCDM | Minimum D in QUMOND | Only one model below one | Correlation |
| ---: | ---: | ---: | ---: | ---: |
| 99.000 | 0.930986 | 0.999874 | 7,043,681 | 0.2189 |
| 84.471 | 0.914787 | 0.993907 | 7,022,737 | 0.2019 |
| 71.082 | 0.893497 | 0.976269 | 7,014,959 | 0.1943 |
| 58.832 | 0.865134 | 0.928388 | 7,010,447 | 0.1864 |
| 48.982 | pending | 0.828266 | pending | pending |

The fraction is 41.98% in the initial conditions and 41.79% at
redshift 58.83. Similar fractions allow the positions to change.
Neighbouring apertures share gas and the two zooms share the initial
phases. The fractions describe one volume and give no independent
galaxy count or evidence for a difference caused solely by gravity.
Differences in linear transfer functions, expansion history and matter
content enter the comparison.

No sphere contracts at the sampled times on the chosen scale.
For QUMOND the minimum falls to 0.82827 at redshift 48.98 in the sphere
centred at (190, 234, 38), outside the target refinement mask. The mean
gas density in the sphere reaches 1.084 times the cosmic mean. At Group
451 the corresponding values are 1.00610 and 0.99553. Smaller regions
could still contract. The calculation compares gas
present at each epoch and cannot follow a particular set of fluid elements.

## Reproduction

Grammar job 1885302 ran the [batch script](job.sbatch) at the
[recorded revision](revision.txt). The calculation used one CPU for
2 min 56 s of elapsed time and peaked at 3.73 GiB. The script verifies
the checksums of both initial grids and [seven snapshots](snapshots.txt).
Only compact measurements and provenance are archived here.

The [estimator](../../tools/g451_box_expansion.py) convolves the gas
density and momentum with a spherical window and the first and second
spatial moments of the window. Subtraction of the centre of mass
and bulk velocity yields the two central moments in
D = 1 + Σ m r·u / (H Σ m |r|²). We verified the periodic sums at
every centre of an asymmetric test grid and recovered D = −1 in a
translated, rotating and contracting flow. For each simulation we also
verified the previous fixed-site measurements, the direct sums at the
extrema and the sums across the periodic boundaries. The absolute
tolerance for the direct comparisons was 2 × 10⁻¹².
The [full measurements](census.json) include the coordinates of the
extrema, the density and velocity statistics, and comparisons with
the initial fields.
