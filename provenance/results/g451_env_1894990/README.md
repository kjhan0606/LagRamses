# Does the same comoving position select a similar external field in both runs?

The rank of a site depends on the model and on the radius used to exclude
nearby matter. At redshift 58.83, only G451 ranks among the three strongest
gas fields in both runs when the exclusion radius is eight parent cells.
Across six sites the median angle between the two gas fields is 85.3 degrees.
At G451 itself the angle is 20.1 degrees. Follow common coordinates to
measure how the two realizations diverge, but measure the environment in
each run before selecting high and low field samples.

[Figure](../g451_envplot_1895020/environment.pdf) ·
[Time series](../g451_envplot_1895020/history.csv) ·
[Site rankings](../g451_envplot_1895020/ranks.csv) ·
[Paired fields](paired.csv) · [All measurements](fields.csv)

## Evolution at G451

The table gives the magnitude of the volume average of the exterior
Newtonian field in units of a₀. It uses the gas in each run, an aperture
of four cells and an exclusion radius of eight cells. Each clock starts
at redshift 99. Equal scale factors correspond to different elapsed times.

| Redshift | ΛCDM time (Myr) | ΛCDM gas | QUMOND time (Myr) | QUMOND gas |
| ---: | ---: | ---: | ---: | ---: |
| 84.47 | 4.58 | 0.047208 | 11.57 | 0.001280 |
| 71.08 | 10.93 | 0.041233 | 27.63 | 0.002483 |
| 58.83 | 20.01 | 0.035334 | 50.59 | 0.004640 |
| 48.98 | — | — | 79.75 | 0.007499 |

All three exclusion radii give a declining gas field in ΛCDM and a
rising one in QUMOND over the three common epochs. At redshift 58.83
the eight-cell cut corresponds to 19.35 proper kpc. Adding CDM to the
ΛCDM gas raises the field to 0.26696 a₀ and rotates it by 0.39 degrees.
The QUMOND column measures the Newtonian source field of its gas.
The simulations also differ in their initial gas perturbations and
expansion histories. These measurements cannot isolate the effect of
the gravity law or demonstrate an external field effect on disc rotation.

## Sensitivity to the choice of environment

The [six sites](../g451_six_1894291/README.md) trace ΛCDM regions in
one G451 volume. They share long waves and do not constitute six independent
galaxy pairs. The additional QUMOND peak serves as a control outside the
ranking. At redshift 58.83 the gas rankings have Spearman coefficients
of −0.029, −0.314 and +0.314 for cuts of four, eight and sixteen cells.
The strongest three share one, one and two sites respectively. The sign
of the correlation changes with the cut.

At G451 the spatial rms of the exterior QUMOND gas field is 1.95 per cent
of its mean vector magnitude for the eight-cell cut. The same rms reaches
92.5 per cent of the spatial rms of the interior field. At the QUMOND peak
the exterior mean almost cancels and the exterior rms exceeds its magnitude
by a factor of 8.23. A small mean alone cannot identify an isolated site.
This rms measures spatial variation and does not determine the tidal tensor.

## Method and validation

Grammar job 1894990 used revision e64df47f0 and seven G451 checkpoints.
The analysis averages the AMR gas density onto the 256³ parent mesh of
the 25 comoving Mpc/h box and deposits ΛCDM particles by cloud in cell.
The aperture includes 257 cell centres within 0.390625 comoving Mpc/h.
For each source, the periodic Poisson solve uses the density minus its
box mean, a seven-point Laplacian and centred differences. Subtracting
the discrete response to the density contrast inside the cut gives the
external vector at each aperture cell. This decomposition uses Newtonian
linearity. We never add a second field to the evolved zoom.

The [checks](checks.json) compare this subtraction to 30 direct solves
that mask the interior and remove the zero mode. The largest component
difference is below 1.3 × 10⁻¹⁴ a₀ and the normalized Poisson residual
is below 2.2 × 10⁻¹². These tests check the decomposition on this mesh.
They do not establish convergence of the AMR force. The two contributions
to the signed inward projection sum to the full projection. See the
[earlier force analysis](../g451_external_1893929/README.md).

[Replay 1895018](../g451_envnext_1895018/fields.csv) used 03f6ec5f8
to recover all 42 ΛCDM rows at redshift 58.83 and pair them with the 21
archived QUMOND rows. Job 1895029 uses the same revision after successful
completion of ΛCDM job 1804836. It checks the checkpoint and scale factor
before forming the fourth pair. The table above predates that result.
Figure job 1895020 used cecaafbc2 to adjust tick spacing. Its two tables
agree byte for byte with those from job 1894998.
