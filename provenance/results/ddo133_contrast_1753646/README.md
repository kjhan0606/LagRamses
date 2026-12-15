# Six outer DDO 133 rings with two interior velocity perturbations

Grammar job 1753646 uses [revision 8042fb2](https://github.com/kjhan0606/LagRamses/tree/8042fb2fea9c8d501a2095c094f9ffc63651a526).
The [input speeds](../ddo133_velocity_1753559/README.md) use the
azimuthal mean radial force and a halo assignment at each stellar
mass. The comparison retains 48 matched sources times nine halo
assignments per family. No observed speeds enter the analysis.

## Metric

For each pair we formed the vector of six QUMOND minus halo
differences in fitted first harmonic speed, in km/s. We added
two independently signed tangential velocity shifts to the
QUMOND curve before the beam projection. One acts within
1.78 kpc and one from 1.78 to 1.85 kpc. Subtracting the two
cumulative inner responses gives the annular coefficient.
The two amplitudes are common across the six rings. The
bound applies separately to each amplitude.

We removed a fitted constant and a term linear in log radius from
the speed difference and both response vectors. We minimized the
Euclidean length of the residual in km/s. The code checks the
unconstrained solution and the optimum along each edge of the box.
A synthetic regression test compares the result with SciPy bounded
least squares. The unbounded fit removes two additional independent
directions, leaving two speed contrasts. A small singular value can
require a large and unphysical shift. The bounded cases test that
sensitivity.

This metric uses additive speeds. The earlier four bends interpolate
log acceleration and remove a power law in speed. The two distances
have different units and cannot be compared directly.

## Files

[summary.csv](products/summary.csv) gives minima and medians over
432 pairs with a fresh minimization at each bound and on each grid.
Resolution and box columns report the Euclidean change of the
residual vector for the indicated pair, holding both velocity shifts
fixed and removing the smooth terms on each grid. The geometry
does not vary with mesh, so the shifts cancel in the grid differences.
The condition number refers to the two projected response vectors.

[fine.csv](products/fine.csv) lists every fine grid residual vector.
Source IDs use [the previous ordering](../ddo133_response_1753579/products/sources.csv).
Offsets 0 through 8 follow each family in
[profiles.csv](../ddo133_velocity_1753559/0/products/profiles.csv).
The extra kernel uses the difference of natural and robust
covariances. All tracer tests start from a restored robust image.
The perturbations describe a restricted sensitivity experiment
and supply no physical prior for the bar velocity.

## Minimum residual norm on the 62.5 pc grid

All numbers in the table are km/s. Each entry is the smallest
six component norm over the full matched grid for one beam and
halo family. The norm is not a per-ring error.

| Bound | Robust NFW | Robust DC14 | Natural NFW | Natural DC14 |
| --- | ---: | ---: | ---: | ---: |
| 0 | 0.19785 | 0.18580 | 0.17159 | 0.15618 |
| 1 | 0.19099 | 0.17117 | 0.14773 | 0.14353 |
| 5 | 0.18238 | 0.15996 | 0.10603 | 0.10860 |
| 10 | 0.17230 | 0.14948 | 0.10125 | 0.10795 |
| Unbounded | 0.13552 | 0.11863 | 0.10125 | 0.10795 |

For the natural beam the unrestricted minimizers lie inside the
10 km/s box. The NFW minimum uses source 42 and offset 8 with
shifts of −3.27 and +6.66 km/s. The DC14 minimum uses source 18
and offset 8 with shifts of −2.41 and +5.56 km/s. For the same
pairs, halving the cell width changes the residual vectors by
0.00901 and 0.01625 km/s respectively. Reoptimizing on the wider
box switches the closest DC14 source to 26.

For the robust beam the unrestricted fit requires core shifts
near −44 and −38 km/s. The two interior responses are nearly
parallel after detrending. The fit does not establish a physical
flow. The two tested interior components cannot erase every
difference across the six rings in the sampled model grid.
Observational discrimination would require a covariance model
and a test of more general gas motions.
