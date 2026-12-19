# Does faster growth bring the gas closer to the ΛCDM distribution?

[Figure in PDF](../peak_gap_plot_1790723/growth.pdf)

![Growth of the amplitude ratio and the RMS difference](../peak_gap_plot_1790723/growth.png)

Grammar 1790715 (eb23f294, 2 min 22 s) read the 14 pilot snapshots at
l_PP from [1790617](../peak_shell_resolution_1790617/). This test uses
one normalization throughout. The same comoving cube spans 0.78125
Mpc/h at z = 98.25 and 84.47. Each pair matches the expansion factor.
The elapsed proper time can differ between the two backgrounds.

We average the gas density contrast on equal blocks. Q denotes QUMOND,
N denotes Newtonian baryons with the same initial fields and background
as Q, and L denotes ΛCDM including CDM. Each operation removes the mean
or the least-squares plane (constant and three slopes) separately from
each field. The first percentage is the change in rms(Q)/rms(L) over
the interval. The second is the change in rms(Q − L). Both increase.
At L14 and 24.41 comoving kpc/h after mean removal, the ratio grows
from 0.0002191 to 0.0002317. The RMS difference grows from 0.06764
to 0.08097. The small absolute Q amplitude explains how these trends
can coexist.

## Effect of switching the baryonic gravity law

At a fixed epoch define R = 1 − ‖Q − L‖/‖N − L‖. A positive R means
the switch reduces the distance to L. For G = Q − N and A = L − N,
the code computes the equivalent expression

    R = (2 G·A − G·G) / [‖A‖ (‖A‖ + ‖A − G‖)].

This avoids subtracting nearly equal norms. The tests cover parallel,
opposite, transverse, null and very small displacements. The cosine
in the last column compares G at the two epochs. The R columns give
fractions. Only the two growth columns give percentages.

| Level | kpc/h | Removed | Ratio (%) | Difference (%) | R at step 8 | R at step 160 | Cosine |
|---|---:|---|---:|---:|---:|---:|---:|
| 13 | 24.41 | Mean | 8.27 | 16.92 | -1.472e-8 | -5.918e-6 | 0.9990 |
| 13 | 24.41 | Plane | 9.56 | 16.47 | -1.101e-11 | -1.559e-9 | 0.5655 |
| 13 | 48.83 | Mean | 4.78 | 20.82 | -2.113e-8 | -7.962e-6 | 0.9997 |
| 13 | 48.83 | Plane | 5.72 | 20.69 | 4.341e-12 | -2.578e-9 | 0.7904 |
| 13 | 97.66 | Mean | 3.19 | 22.68 | -3.300e-8 | -1.208e-5 | 0.9999 |
| 13 | 97.66 | Plane | 3.82 | 22.86 | 4.899e-12 | -1.145e-8 | 0.9773 |
| 14 | 24.41 | Mean | 5.74 | 19.71 | -1.467e-8 | -5.629e-6 | 0.9997 |
| 14 | 24.41 | Plane | 6.77 | 19.52 | -3.857e-12 | 1.535e-9 | 0.7700 |
| 14 | 48.83 | Mean | 3.95 | 21.78 | -2.111e-8 | -7.834e-6 | 0.9999 |
| 14 | 48.83 | Plane | 4.79 | 21.76 | 4.411e-12 | 1.462e-9 | 0.9220 |
| 14 | 97.66 | Mean | 2.96 | 22.94 | -3.299e-8 | -1.203e-5 | 0.9999 |
| 14 | 97.66 | Plane | 3.56 | 23.17 | -4.437e-12 | -4.081e-9 | 0.9941 |

At step 160 the switch increases the mean-subtracted distance by
roughly 6–12 parts per million. Removing a plane brings R much
closer to zero and changes its sign between L13 and L14 at the two
smaller block widths. There is no evidence here for a robust local
reduction. Large-scale gradients dominate the alignment over time.
At the first epoch the L13 half-step check gives the same sign for R
as the full step at all three widths for both projections. Only the
baryon runs change step size in this test. See the half entries in
summary.json. No late half-step test was performed.

The pilot includes one region. The block widths are correlated. L14
adds short wavelengths as well as finer sampling. The fields do not
measure a rotation curve, and proximity to ΛCDM does not measure
agreement with observations. The adopted baryonic transfer functions
come from a GR calculation. These results do not test a relativistic
MOND cosmology.

The job checked both [early](../peak_density_pair_1782648/) and
[late](../peak_density_pair_1782654/) gas amplitudes. It reproduced
the [late L14 decomposition](../peak_contrast_terms_1790689/). Run
`sha256sum -c artifacts.sha256` here to verify the compact copy.
