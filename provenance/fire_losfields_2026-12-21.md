# Can a stellar line-of-sight speed break the rotation curve degeneracy?

We find little separation in the global stellar second moment once
the halo amplitude matches the QUMOND prediction for outer rotation.
For the three systems with suitable gas views the absolute differences
between QUMOND and the median of seven halo forecasts are 0.69, 0.09
and 0.53 km/s. These differences are too small relative to the
uncertainty from the stellar equilibrium assumption for a clean
test under our half-gap criterion.

[Design](fire_losfields_plan_2026-12-21.md) ·
[The three-dimensional test](fire_crossdark_2026-12-21.md)

![Projected stellar rms speeds after two different calibrations of each halo](results/rar_fire_losscore_1799710/los.png)

[PDF](results/rar_fire_losscore_1799710/los.pdf) ·
[Stellar comparisons](results/rar_fire_losscore_1799710/views.csv) ·
[Ring fits](results/rar_fire_losscore_1799710/fits.csv) ·
[Summary](results/rar_fire_losscore_1799710/summary.csv)

## Which velocities enter?

We used the [original gas selection](results/rar_fire_donorgas_1797763/rates.csv)
at 60° inclination. At a beam FWHM of 1 kpc only m11b has suitable
gas rotation, in all eight viewing azimuths. At 2 kpc all eight
m11b views and one view each of m11c and m11h qualify. Labels show
the viewing azimuth. The figures use the 1 kpc beam for m11b and
2 kpc for the other two. These are three simulated galaxies with
overlapping views. The stellar and gas tracers evolved in Newtonian
gravity with dark matter. No external observed velocities enter.

The crosses show the mass-weighted rms stellar line-of-sight velocity
about the stellar mean, including ordered rotation. The triangles
use the stationary tensor virial estimate from the native Newtonian
field. Its squared speed is the stellar mass average of minus the
product of centred line-of-sight position and acceleration. We use
the same estimator for static QUMOND and the transferred dark fields.
The 20 kpc sphere selects the stars and sources. Smaller stellar
apertures use the original force fields. Finite apertures introduce
surface terms and the stars may be out of equilibrium. We measure
the resulting net error using the native field. A small net error
does not establish that each contribution is small.

We average each transferred dark field over azimuth and reflect about
the donor gas plane. We add the target baryons. Each transferred
halo has one mass multiplier across all radii. We set it by matching
the mean squared deprojected first cosine coefficient over six rings
from 7.25 to 9.75 kpc. We used the neutral gas distribution, pixel
grid and beam of the target for each trial. The left panel calibrates
to the actual simulated gas and the right to its hypothetical circular
motion in QUMOND. The blue dots and lines show the median and full
range among seven other haloes. Neither calibration uses stellar
velocities. The orange squares use QUMOND without adjustment.

## The effect of choosing a radial normalization

All entries are km/s. For m11b we give medians across eight azimuths.
The last column compares the native virial prediction to the simulated
stellar motions. The central columns give the absolute difference
between QUMOND and the median halo prediction under three choices of
the gas velocity used for calibration.

| Galaxy | Stellar rms | QUMOND rms | Gas motions | Native circular | QUMOND circular | Native error |
|---|---:|---:|---:|---:|---:|---:|
| m11b | 25.59 | 18.24 | 2.60 | 2.86 | 0.69 | 0.60 |
| m11c | 43.78 | 48.55 | 9.80 | 4.08 | 0.09 | 0.82 |
| m11h | 50.60 | 53.65 | 8.04 | 3.17 | 0.53 | 0.36 |

Using simulated gas to infer the halo can make QUMOND appear closer
to the stellar motions even though the stars evolved in a dark halo.
In m11h the absolute error is 3.05 km/s for QUMOND and 4.99 km/s
for the median transferred halo. Calibrating to the native circular
speeds instead reduces the latter error to 0.12 km/s. The analogous
change for m11c is from 5.03 to 0.69 km/s. The gas calibration
includes pressure, streaming and projection effects.

With the QUMOND circular normalization the native error exceeds half
the model difference in all 18 views at 20 kpc. For m11b the median
difference is 0.66 km/s at 2 kpc beam FWHM. At a 15 kpc stellar
aperture m11h passes the half-gap criterion for the median halo but
fails it for the full donor set. At 20 kpc, the largest shift in
the stellar forecasts across the three grids is below 0.28 km/s.
The m11c difference of 0.09 km/s should not be interpreted as precise.
Changing from 64 to 32 azimuths in the donor field changes individual
stellar speeds by less than 0.001 km/s at this aperture.

[Grammar 1799689](tools/rar_fire_losfields.py) checked the midplane
fields and the tensor projections against particle sums. The field
labels total and Q in the individual tensor files denote the dark
and QUMOND excess terms, respectively. [Grammar 1799710](tools/rar_fire_losscore.py)
adds the baryonic term once. It verified the projected circular
coefficients and actual gas velocities against the original six-ring
tables. The direct stellar second moments agree with the kinetic
tensors. We use known spatial distributions, 3D aperture membership
and mass weights. Real spectroscopy would also require the light
distribution, instrumental resolution and measurement covariance.

## Matching all seven speeds with one halo

After seeing the mean-speed comparisons we asked whether a single
halo could fit every ring and the stellar rms simultaneously. We
used the same seven donor choices. For each donor we minimized
the largest absolute residual in km/s, first for the six rings
and then including the stellar velocity. The best donor can change.
This measures degeneracy over the specified halo set. It does not
make an independent forecast of the stellar speed, since the joint
fit now uses it.

![Minimum maximum errors on six gas rings and the global stellar speed](results/rar_fire_losjoint_1799721/joint.png)

[PDF](results/rar_fire_losjoint_1799721/joint.pdf) ·
[All 3,402 trials](results/rar_fire_losjoint_1799721/trials.csv) ·
[Best fit for each view](results/rar_fire_losjoint_1799721/best.csv) ·
[Apertures and numerical checks](results/rar_fire_losjoint_1799721/report.csv)

| Target | QUMOND gas alone | QUMOND gas and stars | Native circular and virial | Simulated gas and stars |
|---|---:|---:|---:|---:|
| m11b, 1 kpc | 0.618 | 1.802 | 2.472 | 3.162 |
| m11b, 2 kpc | 0.423 | 1.548 | 2.434 | 3.164 |
| m11c, 2 kpc | 0.065 | 0.086 | 0.733 | 2.346 |
| m11h, 2 kpc | 0.103 | 0.558 | 0.163 | 2.991 |

The numbers give the minimum maximum residual in km/s at the 20 kpc
stellar aperture. Entries for m11b are medians across viewing angles.
The QUMOND target uses circular gas speeds and the virial estimate
for the stars. The native circular control does the same with the
unmodified Newtonian force. The last column uses the actual gas and
stellar velocities of the simulation. The native halo itself is
excluded from the fit in all columns.

For the m11b QUMOND prediction at 1 kpc resolution, the best halo
changes from m11d for gas alone to m11i for the joint fit at all eight
angles. The joint residual ranges from 1.73 to 1.85 km/s. Changing
the stellar aperture to 10 kpc gives the same range to two decimals.
The m11c and m11h joint fits at 20 kpc use m11h and m11i respectively.
Their mass multipliers are 0.94 and 2.84, so the latter fit requires
a substantial normalization change. In all 18 views at least one
donor reproduces the seven QUMOND targets to within 2 km/s. The
2 km/s threshold is illustrative. The largest change in the optimum
under the two grid checks is 0.061 km/s for these QUMOND targets.

The larger errors for the actual simulated motions show that halo
transfer and the velocity assumptions can fail even within Newtonian
gravity. For m11b even matching the exact native circular and virial
predictions gives a larger residual than matching QUMOND. A failure
to find a close fit with a small set of transferred haloes cannot
exclude ΛCDM. These results motivate a comparison with resolved
stellar kinematics or independently constrained halo structure
before assigning discriminating power to a global second moment.

### Numerical optimization

[Grammar 1799721](tools/rar_fire_losjoint.py) used a single mass
multiplier k ≥ 0 per halo. On the domain where every squared speed
is nonnegative the speed vector is A √(b + k d). The square root
acts component by component. The first six rows of A implement
the beam and interpolation weights. The last row selects the
stellar rms. We checked the old fits before optimizing. On each
interval the positive and negative parts of A bound each residual
by evaluating the square roots at the two endpoints. This gives
a lower bound on the maximum absolute residual. A feasible
midpoint supplies an upper bound. The search bounds the large-k
tail using |√(b + k d) − √(k d)| ≤ √|b| and positive projected
dark-only speeds. It subdivides the remaining intervals until the
gap in the bounds is at most 10⁻⁶ km/s in floating-point arithmetic.
That tolerance concerns optimization only. It is much smaller than
the physical and numerical uncertainties of the field predictions.
