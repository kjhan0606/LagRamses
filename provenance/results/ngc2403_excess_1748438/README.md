# NGC 2403 pilot on Grammar, job 1748438

The [analysis](../../rar_zoom_equal_gbar.md) uses 64 rings from [job 1324385](../ngc2403_external_halo_1324385/README.md).
The speed interval at each radius extends k times the quoted error either
side of the target speed. Each column gives the minimum k for simultaneous
coverage. Geometry varies coherently for observed targets. The QUMOND target
uses the nominal geometry. All fits use the same baryon field at fixed M/L.

| M/L | Spherical declining density vs QUMOND | Spherical declining density vs data | Fixed QUMOND vs data | Declining excess vs data |
| ---: | ---: | ---: | ---: | ---: |
| 0.29 | 0.019682 | 1.00169 | 101.73 | 1.07333 |
| 0.41 | 0.009494 | 1.15900 | 56.71 | 1.17990 |
| 0.50 | 0.004377 | 1.28862 | 27.45 | 2.04787 |
| 0.70 | 0.000947 | 2.13123 | 11.84 | 6.61051 |

A nonnegative, nonincreasing spherical density can mimic each computed
QUMOND curve to within 0.020 times the quoted speed errors. Different
profiles minimize the error against observations. The spherical class
allows a free density in every shell subject to ordering and positivity.
No halo mass prior, equilibrium constraint or formation history enters.
These minima are deterministic tolerances. They provide neither Gaussian
significances nor a ranking of cosmological models. The maximum normalized
residual is sensitive to small formal errors, including 0.22 km/s at
5.47 kpc and 0.21 km/s at 10.93 kpc. No systematic floor was added.

No eligible pair passes 0.03 dex across all four M/L values. Only the
1.47 and 2.37 kpc pair passes 0.05 dex, with a maximum mismatch of
0.04370 dex. At M/L 0.50 the outer minus inner acceleration excess in
units of 1e-12 m/s² is −28.40 for the data (range −41.69 to −17.62),
+4.02 for QUMOND and −2.61 for the photometric NFW model. The sign of
the observed contrast agrees with NFW, but neither prediction lies in
the quoted range. The range allows one quoted speed error at each ring
and the full shared geometry interval. No correction for streaming,
beam, or radial variation in M/L enters. This pilot does not supply
an independent test at equal baryonic acceleration.

## How much can all 64 speeds distinguish a fixed pair?

Condition on the numerical QUMOND mean and one admissible halo mean
from density_vs_qumond at the same M/L. Suppose independent Gaussian
errors have the quoted standard deviations in km/s under both models.
Give each mean prior probability one half. The log likelihood ratio
projects the whitened speeds onto the difference of the whitened
means about the midpoint. Under either hypothesis the signed distance
to the decision plane has unit variance and mean D/2 toward the
correct side, where D is the Euclidean norm of the standardized
difference. Even an optimal classifier therefore has mean success
Phi(D/2), with Phi the standard normal cumulative distribution.
A deterministic function of the same speeds cannot improve the optimum.

Each standardized difference is at most k in magnitude. Hence D <= 8k
and mean success is at most Phi(4k). The numbers below use only the
archived envelope, with upper bounds rounded upward. No run was repeated.

| Stellar M/L | D upper | Mean success upper |
| ---: | ---: | ---: |
| 0.29 | 0.15746 | 53.14% |
| 0.41 | 0.07595 | 51.52% |
| 0.50 | 0.03502 | 50.70% |
| 0.70 | 0.00758 | 50.16% |

The same bounds hold if a shared positive semidefinite covariance
is added to the diagonal covariance. If the independent component
has only a fraction f of every quoted standard deviation, replace
8k with 8k/f. Arbitrary correlations at fixed marginal errors need
not respect the original limits. The scorer now also evaluates the
actual standardized norm for future runs. The archived JSON predates
the new field and remains unchanged.

A classifier required to work for every admissible profile must also
work for the constructed one. An average over a cosmological halo prior
may be very different. The profiles differ by M/L. The bounds do not
measure likelihoods for the observed galaxy, halo abundance, or numerical
force errors. Independent information on the halo or a force component
away from the disc could break the radial degeneracy.

## A vertical prediction conditional on matching the rotation curve

At fixed spherical radius s, any centred spherical halo has vertical
restoring acceleration equal to z/s times the equatorial halo acceleration.
For the nominal geometry and M/L 0.50, use the QUMOND speed Q, baryon
speed B and quoted speed error sigma at s in the [ring table](../ngc2403_external_halo_1324385/rings.csv).
Require agreement within k = 0.004377 times sigma, rounded up from the
simultaneous optimum. At height z = 1 kpc the required halo contribution is

    E_z = z [(Q ± k sigma)² − B²] / s²

at cylindrical radius R = sqrt(s² − z²). Convert (km/s)² per kpc to
m/s² with the factor 10^6 / (3.0856775814913673 × 10^19). The bounds
below are rounded outwards. The radii are examples, not a search for
a maximum difference.

| s (kpc) | R (kpc) | Lower E_z (10^-12 m/s²) | Upper E_z (10^-12 m/s²) |
| ---: | ---: | ---: | ---: |
| 1.47 | 1.07745 | 33.8931 | 33.9223 |
| 2.37 | 2.14870 | 22.7211 | 22.7311 |
| 5.47 | 5.37782 | 7.95583 | 7.95631 |

Each interval is necessary. Simultaneous shell constraints can narrow
the intervals. The widths describe the imposed closeness to a numerical
curve. They omit force errors, baryon uncertainty and measurement noise.
These are excess forces only. The archived midplane table cannot supply
the vertical QUMOND excess or an observed restoring force.

### Joint vertical and radial fit with an independent stellar normalization

The vertical sampler reads four archived 64 kpc fields. In addition to
the original medians, retain means over 64 azimuths of the inward
midplane acceleration and the mirror-averaged restoring acceleration at
heights 0.5 and 1 kpc, sampled at the same spherical radius s. Interpolate
only the Newtonian means between M/L 0.50 and 0.70. The gas stays fixed
and Newtonian forces are linear in the stellar density. A median need
not obey the same interpolation. Fit each QUMOND endpoint separately.

Use one M/L across all 192 components. A nonnegative sum of uniform
spheres ending at the sampled radii represents every nonnegative,
nonincreasing shell density. For edge u and unit inward acceleration
at u, the midplane response at s is min(s/u,(u/s)^2). Multiply by z/s
for the vertical component. Minimize the largest absolute acceleration
residual with a linear program after scaling by the largest absolute
input component. The reported M/L is one feasible optimizer and may
be nonunique. The fit uses no measured vertical force or halo prior.

The grid runner checks the mean forces against the archived field
sampler before comparing all 25 ordered pairs of sampled grids per
QUMOND target. Report matched and crossed grids separately. Neither
the grid spread nor the optimization tolerance bounds the continuum
error. The fits are planned diagnostics and are absent from job 1748438.
