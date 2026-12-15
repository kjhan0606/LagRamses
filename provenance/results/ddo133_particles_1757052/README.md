# Can a zoom resolve the imposed halo quadrupole?

Grammar 1757052 completed in 28 s. The nominal CDM particle masses
are 24,891 and 3,111 solar masses at levels 12 and 13. All eight
complex coefficients were recovered from the original force inputs
and all 16 sampling checks passed.

For the six shell and centre combinations with contrast 0.30, the
predicted complex RMS relative to contrast is 6.7–10.1 percent at
L12 and 2.4–3.6 percent at L13. The third shell spans 138–174 arcsec.
Here the two centre assumptions give very different requirements.

| Centre | Contrast | L12 count | L13 count | L12 relative RMS | L13 relative RMS | Count for 10 percent |
|---|---:|---:|---:|---:|---:|---:|
| P3 | 0.0340 | 16,075 | 128,599 | 63.5% | 22.4% | 648,167 |
| Iorio | 0.1486 | 18,034 | 144,268 | 13.7% | 4.8% | 33,868 |

The simulated P3 third-shell axis error at the 90th percentile drops
from 23.15 to 7.69 degrees. Counts apply to the shell itself. A global
million-particle cut does not guarantee any particular local precision.
Check the force contribution before demanding enough particles to
measure a weak component to high relative precision.

## Construction

Use the two centres and the [four-zone halo densities](../ddo133_quadnoise_1754679/README.md)
used in the spectral mock experiment. Reconstruct the spherical component
from (g_Q − g_bar) r² / G, with ring-averaged inward accelerations, and
check the radial and tangential force fit against each archived complex
coefficient. Boundaries in arcsec are 64, 101, 138, 174 and 210 at 3.5 Mpc.
The trial particle masses use the extended, M/L 0.3, zero-offset
[photometric mass scenario](../ddo133_parent_screen_1755010/README.md)
and the cosmic CDM fraction in the parent namelist. The fitted extra mass
is treated as CDM in this forecast. No evolved particle catalogue enters.

For particles centred on a specified origin with z along the disc normal,
define u = (x − i y)/r and take 15/4 times the mass-weighted mean of u²
in each spherical shell. For the assumed density
1 + sin²(theta) Re[c exp(2i phi)], the isotropic mean of sin⁴(theta) is
8/15 and the azimuthal average supplies a factor of 1/2. Thus this
estimator recovers c, including its phase. Under independent sampling
with masses independent of angle, the mean squared complex error is
(7.5 − |c|²)/N_eff, with N_eff = (sum m)² / sum m². Rotation through
alpha multiplies c by exp(−2i alpha). The physical axis is −arg(c)/2
modulo 180 degrees.

Each shell uses 128 independent angular rejection samples at each
predicted particle count. Radii sit at the shell midpoint because c
is constant in a shell. The test checks rotation, shell membership,
unequal mass normalization, complex bias and measured RMS against
the sampling law. Relative denotes predicted complex RMS divided by
|c|. Angle90 is the 90th percentile absolute axis error in degrees.
The 10 percent column is a planning illustration. No particle count
alone establishes convergence of the gravity field, gas motions,
disc orientation or the prevalence of the mock halo shapes.

[All shell measurements](products/resolution.csv) · [Run summary](summary.txt)
