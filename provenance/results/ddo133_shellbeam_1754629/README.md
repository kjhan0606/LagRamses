# DDO 133 velocity centroids for spherical force matches

Grammar job 1754629 used [revision 5e2c7c4](https://github.com/kjhan0606/LagRamses/tree/5e2c7c459fbd70898e938cd9c99fd8e8a2b599c9).
This experiment extends the [matched mean force test](../ddo133_shellflow_1754603/README.md)
to [nine deprojected mass maps](../ddo133_remap_1754481/README.md).
The stellar mass-to-light ratio is 0.3. The fixed gravitational fields
include asymmetric orders one to five. The radial domain is 64–210
arcsec. Every view has a spherical fit with nonnegative density
and a second fit requiring density to stay constant or decrease.
These fits minimize peak absolute circular speed error at the 147
gas radii. The [profile table](products/profiles.csv) reports the
error and the minimum slope of GM against cubed radius. An independent
linear feasibility check brackets each positive optimum.

## Projection and beam

The gas runs use two widths for smoothing the observed initial log
density profile and either closed boundaries or equilibrium reservoirs.
Each of the 108 trajectories gives twelve outputs at 10 Myr intervals.
The [audit](products/audit.csv) records the force prescription, gas
parameters and conservation checks. The [coefficient array](products/centroids.npz)
has axes of trajectory in audit order, elapsed time, beam, harmonic
order (1 and 3) and ring. The reference orientation at 11 arcsec
smoothing must reproduce the previous intrinsic coefficients for
both boundaries within 1e-10 km/s.

Projection uses the same sky points for every geometry. On a 1 arcsec
disc grid the model interpolates the evolved tracer density Σ and
velocity separately. For beam B the velocity centroid is

    [B ∗ (Σ v_los)] / [B ∗ Σ].

Both beam covariances come from the robust and natural map metadata
and are transformed into the trial disc plane. The intrinsic control
samples velocities without spatial smoothing. The two beam tests
use the same robust source map. The model assumes optically thin
emission proportional to tracer density and zero emission outside
the annulus. It excludes channel masking, noise and line fitting.
No observed velocity data enter the calculation.

## Distances

The [individual matches](products/matches.csv) compare QUMOND with
each spherical construction at common geometry, boundary condition
and smoothing width. Matched uses equal ages. Free selects the closest
of twelve halo ages for each QUMOND state. Third uses only order three.
Joint combines both complex orders with equal weights. Local projects
out a constant and slope in log radius from both quadratures of both
orders. The [summary](products/summary.csv) gives the ranges over 36
configurations per QUMOND age. Each distance is a six-ring Euclidean
norm in km/s. The values cannot be interpreted as individual ring
errors or detection significance.

## Results

Positive shell densities reproduce the QUMOND mean force at all 147
gas radii in each view. The nonincreasing alternative gives a peak
circular speed discrepancy of 0.399–0.487 km/s across the nine views.
Neither reconstruction establishes a dynamically stable halo or
a cosmological formation history.

For a QUMOND age of 60 Myr, allowing the positive spherical model to
choose its own age gives the following distances across 36 matched
gas and viewing configurations.

| Beam | Third | Joint | Local |
|---|---:|---:|---:|
| Intrinsic | 2.133–2.773 | 2.544–3.556 | 0.480–0.551 |
| Robust | 2.049–2.684 | 2.449–3.476 | 0.393–0.456 |
| Natural | 1.941–2.563 | 2.344–3.385 | 0.320–0.366 |

The broader natural beam suppresses local structure more strongly
than the full contrast. The nonincreasing fit gives natural-beam
joint distances of 2.111–3.185 km/s at the same source age. Matching
the mean field exactly does not minimize the differences in velocity
centroids. The joint distance for the positive fit with natural
weighting is only 0.359–0.424 km/s at a QUMOND age of 10 Myr.
The 60 Myr example carries no independent age constraint.

The contrast surviving a matched radial force comes from the
asymmetric forcing and the resulting velocity and density evolution
within this setup. The comparison holds the gas settings and view
common. A flexible nonspherical potential, a different forcing
history or independent nuisance choices could change the separation.
