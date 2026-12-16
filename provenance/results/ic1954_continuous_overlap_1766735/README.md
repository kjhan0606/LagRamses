# Continuous physical halo matches for the blind IC 1954 window

Grammar job 1766735 completed in 8 seconds with exit 0.
The analysis read the two frozen photometric prediction tables,
verified the nine archived halo samples for each geometry and density
field, and retained the registered 40, 72, and 104 arcsec rings.
No observed speeds or velocity errors enter the fit. The code varies
the stellar-to-halo relation offset from −0.15 to +0.15 dex and
the concentration offset from −0.11 to +0.11 dex. NFW and DC14
forces use the same physical profiles and stellar mass anchor as the
original comparison.

We search for a single physical halo for each candidate match.
We start from a 21 × 21 grid and refine selected pairs with
bounded optimization. For a common additive offset, the minimized
maximum residual across the rings equals half the range of the raw
speed difference. For a common additive offset and slope, it equals
one quarter of the absolute second difference. The secant interval
is the same on both sides of the centre ring. Reported positive
residuals are achieved by a feasible candidate. The search does
not certify a global positive separation.

| Source terms | Halo family | Absolute | Free speed offset | Free offset and slope |
| --- | --- | ---: | ---: | ---: |
| Any archived field in each model | NFW | 2.7914 | 0.2525 | 0.1603 |
| Any archived field in each model | DC14 | 0.0298 | approximately 0 | approximately 0 |
| Same density field and geometry | NFW | 7.7685 | 1.9168 | 0.8621 |
| Same density field and geometry | DC14 | 0.6838 | 0.6273 | 0.5847 |

Residuals are in km/s. For the DC14 constant-offset match, QUMOND
uses the S4G centre and H I orientation. DC14 uses the survey
centre and infrared orientation. Both use the 64 kpc periodic
box, a 512³ mesh and twice the nominal CO conversion. The DC14
stellar-to-halo offset and concentration offset are +0.046775
and +0.046990 dex. Adding 0.234998 km/s to its three speeds
matches QUMOND within 1e-12 km/s. A separate candidate has an
absolute maximum residual of 0.029825 km/s without an offset.

Fixing the centre and orientation to any one registered choice
leaves a best-found DC14 residual of 0.465–0.591 km/s after removing
offset and slope. Fixing the entire density field as well leaves a
best-found minimum of 0.585 km/s. The exact pooled coincidence
demonstrates non-identifiability of the conditional three-ring
shape across the tested imaging alternatives. It does not estimate
which geometry the actual galaxy has, observational detectability,
or the strength of a test using other rings or the full velocity
cube. The comparison retains the velocity mask.
