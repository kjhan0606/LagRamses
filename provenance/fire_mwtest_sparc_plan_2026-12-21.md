# Where can SPARC sample the acceleration profiles of the three simulated discs?

Use the [original FIRE fields](fire_mwtest_2026-12-21.md) and the same
two radial intervals as the [sky test](fire_mwtest_sky_plan_2026-12-21.md).
This is an exploratory search for baryonic coverage. It does not use
observed rotation speeds or errors, catalogue flat speeds, fitted halo
parameters, or the outcome of the projected gas test.

Use SPARC radii and signed squared gas, disc and bulge velocities only.
Test the catalogue distance and its quoted lower and upper endpoints
separately. At a fixed angular position the baryonic acceleration
inferred from surface brightness and gas column density is independent
of distance under homologous scaling. The physical radius changes.
Require catalogue quality 1 or 2 and inclination from 30° through 75°.
Cover [7,10) and [10,14) kpc with at least two distinct measurements
per interval. The first and last radii must lie within 1 kpc of the
respective edges, and consecutive gaps within an interval must not
exceed 1.5 kpc. Coverage does not guarantee angular resolution.

At each sampled position interpolate the original 512³ simulated
Newtonian baryonic acceleration linearly in radius. Require agreement
to within 0.05 dex at every measured point in both intervals. Also
tabulate 0.03 and 0.10 dex to expose threshold dependence. These
are design tolerances, not measured uncertainties. Use nominal
coefficients (1, 0.5, 0.7) for gas, disc and bulge. Check whether
any single coefficient vector in [0.8,1.2] × [0.3,0.7] × [0.5,0.9]
works via linear inequalities. Also require one common vector across
all three distance choices in a separate robustness test. No guarantee
is implied between distance samples. Check the entire mass box at
the catalogue distance by evaluating all corners.

Report unique hosts and separate the earlier 99, the three pilot
galaxies and the [exposed NGC 5963 case](rar_p2_ngc5963_exposure_20261219.md)
from candidates for additional checks. Exclusion from those lists
cannot prove blindness. A match in radial force cannot establish
three-dimensional similarity, a QUMOND field or an observed rotation
curve. No model fit to observed velocities or release of a validation
galaxy is authorized by this search.
