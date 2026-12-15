# Stellar velocity gate across L6 and L7

The first analysis (1756013) stopped at an empty L6 aperture.
Grammar 1756029 used 1971f06 and retained empty apertures with
undefined velocity moments. We examine one-based steps 3–5, ending
at the first [L7 seed](../qumond_sevencheck_1755981/README.md).
For each step we match stars present before new star formation to
their final masses by ID. Position and velocity must match the
particle update. We verify both half-kicks and velocity continuity
between steps. The initial velocity is the first pre-kick velocity
in the record, expressed using the evaluation epoch units.

The native test uses the maximum Cartesian velocity dispersion
above 20 km/s and stellar density above 0.1 in hydrogen number
density units. We reconstruct the six covariance entries for each
dense octet, match them to logged tensors and check counts and
decisions. The between column gives the fraction of the variance
along the largest component attributable to different mean velocities
of cohorts grouped by first recorded step.

The second test uses cubes of side 5, 10 and 20 proper kpc centred
at the L7 birth coordinate or the centre of the original pooled cube.
The conversion from mass per simulation volume to stellar density
uses the logged native density at each step. The L7 location is
retrospective. The fixed cubes do not replace the actual gas or
exclusion tests. No dynamics are recomputed.

## Results

All 216 native sites agree with the logged covariance and gate.
At steps three and four no site passes. At step five, the largest
L6 dispersion is 19.898 km/s and none of eight pass. On L7, 23
of 64 pass and the largest dispersion reaches 21.246 km/s.

The L7 octet containing the seed has 32 pre-existing stars. Their
largest dispersion is 20.752 km/s along z. Different cohort means
account for 73.46% of that variance. Their first recorded velocities
give a maximum dispersion of 22.654 km/s. The threshold was already
exceeded by that fixed selection before adding the recorded kicks.

| Step five at the L7 seed position | L6 count | L6 max (km/s) | L7 count | L7 max (km/s) |
|---|---:|---:|---:|---:|
| 5 kpc | 4 | 17.39 | 16 | 20.40 |
| 10 kpc | 32 | 101.90 | 141 | 101.04 |
| 20 kpc | 145 | 102.85 | 894 | 104.80 |

The matched 5 kpc cube retains a change of decision with sparse
sampling. The 10 and 20 kpc cubes include the opposed streams.
Their agreement cannot establish convergence of local pressure
support. At the pooled centre even the 5 kpc L6 cube is empty
at step five. Centre, sampling and aperture size all matter. These
diagnostics do not establish a physically preferred seed rule.

[Native sites](native.csv) · [Matched cubes](common.csv)
