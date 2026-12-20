# QUMOND predictions at the radii of seven WALLABY galaxies

[Figure (PDF)](rar.pdf) · [Accelerations](predictions.csv) · [Statistics](stats.csv) · [Matched changes](shifts.csv)

![QUMOND predictions and logarithmic residuals for the two stellar mass priors](rar.png)

Each pair of symbols refers to the same angular ring. The line joins
two estimates of stellar mass. The upper panel shows the inward
component of the numerical QUMOND field against the Newtonian
acceleration of the baryons. In the lower panel we divide by

g_RAR(b) = b / [1 − exp(−√(b/a₀))],  b = g_bar,  a₀ = 1.2 × 10⁻¹⁰ m s⁻².

The reference is a function of the predicted baryonic acceleration.
Neither axis uses the measured rotation velocity. The distances
cancel at fixed angular geometry, surface density and relative disc
thickness. The horizontal coordinate changes with the stellar mass
prior. These are model predictions. They do not measure intrinsic
scatter or a deviation in observed velocities.

## Grammar 1795199

We used the seven galaxies with flag 0 from the
[H I reconstruction test](../rar_p2_map_transfer_1795190/README.md).
The analysis independently recomputed the selection of the smoothing
strength on the other six galaxies. It also checked that every
selected set of radii admitted a spherical halo with nonnegative,
nonincreasing density in the baseline calculation.

We averaged log₁₀(g_Q/g_RAR) within each galaxy, then averaged the
seven means with equal weight. All 25 rings have positive b and g_Q.
The outer subset excludes each first ring, centred half a beam from
the origin. Counts refer to rings with a negative residual.

| Stellar mass prior | All 25, dex | Negative | Outer 18, dex | Negative |
| --- | ---: | ---: | ---: | ---: |
| Constant star formation rate | −0.0721 | 25 | −0.0347 | 18 |
| Formed mass | −0.0729 | 23 | −0.0327 | 16 |

The [paired differences](report.json) give median absolute changes
of 0.00190 and 0.00243 dex at the 18 outer radii when switching
from the original H I smoothing strength to the one chosen from
other galaxies. Switching stellar priors changes the residual by
a median of 0.00854 dex at those radii. At half a beam the gas
reconstruction changes the residual by as much as 0.082 dex in
J123636+063715. These changes do not account for all uncertainties
in either mass distribution.

## Interpolation and the numerical field

For a local diagnostic set g_loc = b [1 + √(1 + 4a₀/b)] / 2.
This uses the same interpolation function as the QUMOND solver
but depends only on the radial baryonic acceleration at the ring.
We checked the identity

log₁₀(g_Q/g_RAR) = log₁₀(g_loc/g_RAR) + log₁₀(g_Q/g_loc).

The first term isolates the choice of interpolation function at
the measured b. The second includes the full three-dimensional
field, the assumed source geometry, periodic boundaries and
discretization. We cannot attribute it to disc geometry alone.
The local prescription never replaces either Poisson solve.

In [the numerical tests](../rar_p2_map_sensitivity_1795210/sensitivity.csv)
we repeat the field calculation after changing one setting. We
keep the same angular radii, stellar priors and H I reconstruction.
The fine mesh halves the cell width at the original box size.
The wide box doubles the domain at the original spacing. Both
use 512³ cells. The last two trials separately double the scale
heights of both components or the taper width from one to two
beams on the original 256³ mesh.

## Results from Grammar 1795210

Both axes change when the inferred mass distribution changes. The
table gives mean logarithmic residuals with equal weight per galaxy.
Each entry lists the constant star formation rate prior first and
the formed mass prior second. The last column is the largest absolute
change from the baseline at any of the 18 outer rings under either
prior, in dex.

| Change | All rings | Exclude half-beam ring | Largest outer shift |
| --- | ---: | ---: | ---: |
| Baseline | −0.0721 / −0.0729 | −0.0347 / −0.0327 | 0 |
| Half the cell width | −0.0690 / −0.0695 | −0.0345 / −0.0322 | 0.0021 |
| Twice the box width | −0.0714 / −0.0724 | −0.0339 / −0.0321 | 0.0052 |
| Twice both scale heights | −0.0570 / −0.0576 | −0.0302 / −0.0280 | 0.0160 |
| Twice the taper width | −0.0732 / −0.0736 | −0.0361 / −0.0336 | 0.0033 |

For the baseline calculation the local interpolation term averaged
+0.00224 and +0.00203 dex across all radii. The corresponding field
terms were −0.0743 and −0.0749 dex. The interpolation term alone
cannot explain the negative residual. At individual radii the
dependence on scale height reached 0.049 dex. The two spacings
test sensitivity over a factor of two and do not establish a
continuum limit.

[All 70 fits](../rar_p2_map_sensitivity_1795210/spherical.csv)
admit an exact match at the sampled radii for a spherical halo with
nonnegative, nonincreasing density. This also holds for the separate
fits omitting the inner ring. The 70 fits describe seven galaxies,
two stellar mass priors and five numerical or structural choices.
They are correlated. The result does not test the frequency of such
haloes in ΛCDM, or agreement between rings.

A residual from the empirical RAR is therefore not sufficient to
separate these models in this sample. The next comparison should
specify a distribution of halo profiles independently of these
circular speeds and propagate the beam and noncircular motions
to the observed quantities. The half-beam ring requires particular
care because it contributes strongly to the mean and depends on
the adopted vertical and radial profiles.
