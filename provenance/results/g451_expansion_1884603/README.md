# Gas expansion at two sites in the G451 box

The gas expands more slowly relative to the Hubble flow in ΛCDM
at the G451 site and in baryon-only QUMOND at the other site.
This ordering is present in the initial conditions. The later contrast
cannot establish a signature of the gravitational force law. Both sites
are still expanding in all seven available outputs on the scales tested.

## Choosing the gas

Grammar job 1884603 read two initial grids and [seven checkpoints](snapshots.txt).
For the first site we rounded the centroid of the 2,015 traced parent
cells to the nearest base cell, (126, 126, 127). The second site at
(190, 234, 38) was the [QUMOND density maximum](../g451_sf_coverage_1884299/)
in a uniform parent near redshift 49, expressed in G451 coordinates.
It lies outside the refined target. The original collisionless ΛCDM
parent selected G451 by halo mass at redshift zero. These choices
favour different models and use different epochs. The two sites share
a single realization of the initial phases.

We used the level-8 gas grids at redshift 99. For each evolved
snapshot we summed the gas mass and momentum of the leaves in every
level-8 parent cell. We divided the momentum by the mass to obtain
the peculiar velocity. Each cell in the resulting 256³ grid spans
25/256 comoving Mpc/h. The common grid makes the measurement scales
equal. The spatial resolution of the underlying evolution still
differs between the two sites.

## Expansion relative to the local cosmological background

For each aperture let **r** be a proper cell position relative to
the gas centre of mass and **v** the peculiar velocity after subtracting
the mass-weighted mean. For gas of mass *m* in each cell, we measure

    D = 1 + Σ m (r · v) / [H(a) Σ m |r|²].

The first term accounts for expansion at the Hubble rate in each
cosmology. The second measures how relative motion changes the rms
radius. Positive D means that the rms proper radius of the gas
selected at that instant is increasing. D below one indicates slower
expansion than the background, with contraction only for D below zero.
Gas can cross the aperture between outputs. A difference of radii at
successive times would therefore include a change of membership.

The table uses two identical spheres, each containing the 257 cell
centres within four base spacings. The radius is 9.67 proper kpc at
redshift 58.832 and 11.58 proper kpc at 48.982.

| Redshift | ΛCDM at G451 | QUMOND at G451 | ΛCDM at the QUMOND site | QUMOND at its own site |
| ---: | ---: | ---: | ---: | ---: |
| 99 | 0.96605 | 1.00006 | 1.00392 | 0.99987 |
| 84.471 | 0.96036 | 1.00056 | 1.00445 | 0.99391 |
| 71.082 | 0.95340 | 1.00142 | 1.00514 | 0.97627 |
| 58.832 | 0.94474 | 1.00314 | 1.00609 | 0.92839 |
| 48.982 | pending | 1.00610 | pending | 0.82827 |

The reversal is also present at redshift 58.832 with apertures of
two and eight cells. In the original irregular G451 trace, D is
0.96323 in ΛCDM and 1.00229 in QUMOND at that epoch. A model with a
smaller D can still have a larger absolute expansion rate because
the two Hubble rates differ. At redshift 58.832 these rates are
17.50 and 6.92 km/s per proper kpc, respectively.

At redshift 48.982, QUMOND gives D of 0.696, 0.828 and 0.905 around
its own site at radii of two, four and eight cells. For the middle
aperture the projected rates range from 0.750 to 0.888 across all
directions. The mean gas density in the aperture is 1.084 times the
cosmic mean. Its central cell reaches 1.482 times the mean. These
measurements leave open the possibility of collapse on smaller scales.

## Dependence on the longest waves

We projected the gas density and each component of peculiar velocity
onto the three pairs of fundamental Fourier modes of this periodic box.
The table gives the fraction of the spatial variance on the base grid,
after removing the mean. We summed the power over all velocity components
before taking the ratio.

| Redshift | ΛCDM density | QUMOND density | ΛCDM velocity | QUMOND velocity |
| ---: | ---: | ---: | ---: | ---: |
| 99 | 0.01510 | 0.99831 | 0.45399 | 0.99921 |
| 58.832 | 0.02058 | 0.90608 | 0.45444 | 0.98539 |
| 48.982 | pending | 0.86076 | pending | 0.98120 |

The global velocity variance and the relative motion inside each
aperture probe different scales. At redshift 48.982, the fundamental
modes supply −0.01788 of D − 1 at the QUMOND site. The remaining modes
supply −0.15386. Both terms use the full gas masses. Subtracting a
velocity component after evolution does not simulate a box with
different initial modes or measure an external gravitational field.

## Checks and limitations

The [analysis](../../tools/g451_expansion.py) tested a known Fourier
mixture, translation, rotation, isotropic expansion and an anisotropic
linear flow. Every cell has unit coverage on the base grid. We checked
the box gas mass, the mean and maximum in the trace, each QUMOND peak
position and amplitude, and the last bulk speed against earlier records.
The [batch job](job.sbatch) verified the initial fields, checkpoint
checksums and [source records](sources.sha256). It took 141 seconds on
one CPU and wrote [summary statistics](expansion.json) without new field
dumps. The [artifact checksums](artifacts.sha256) cover the compact files.

These diagnostics do not identify a rotating disc. A test of selection
would require sites chosen in both parents with comparable initial
overdensity and flow, plus independent volumes or phases. Even a
reproducible difference between these cosmologies can reflect the
different transfer functions, matter content and expansion histories.
