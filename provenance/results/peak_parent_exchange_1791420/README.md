# How much does the gravity comparison depend on the choice of gas map?

Grammar 1791420 (150a99ef) used the [calibrated parent runs](../peak_parent_growth_1790861/)
at z = 48.982. In the same 100 Mpc/h periodic box one L8 cell spans
11.581 proper kpc. We compared the signed differences QUMOND minus
Newtonian gravity with CDM at six sites and four radii. In five of
the 24 cases the sign changed when we exchanged the full gas maps
at a smoothing width of 1.5 cells. Four cases changed sign at all
three widths. These locations were identified after looking at the
results. They are exploratory.

| Site | Proper radius (kpc) | Gas from QUMOND | Gas from ΛCDM |
|---|---:|---:|---:|
| l_PP | 69.49 | −1.230 | +0.146 |
| q_PP | 46.32 | +0.309 | −0.619 |
| q_PP | 92.65 | +2.057 | −0.088 |

Values are differences in inward peculiar acceleration in units of
10⁻¹² m/s² at σ = 1.5 cells. The table covers the two selected zoom
sites. The other reversal occurs at q_MM at 46.32 proper kpc.
The gas terms at q_PP at 46.32 kpc are +0.113 and +0.089 in the
same units. A separate exchange of the exterior gas tests how the
field responds if we hold the entire local distribution fixed.

The code reproduced 48 aperture means, checked the Gaussian particle
integral against the noncentral chi-squared distribution, and verified
both decompositions of the evolved difference. The largest relative
Poisson residual was 1.31e−12 or less. This tolerance does not bound
the resolution error. Grammar 1791427 awaits 1790865 for the same
comparison near z = 9. Run `sha256sum --strict -c artifacts.sha256`
to verify the archived files.

## Gravity at fixed gas distribution

We use the six original positions and both calibrated gas snapshots.
For each full periodic 256³ map we solve the Newtonian and QUMOND
Poisson equations with the simple interpolating function and
a₀ = 1.2 × 10⁻¹⁰ m/s². The code takes the Newtonian and additional
source terms from this solve. It applies isotropic Gaussian smoothing
after the nonlinear step and integrates each source inside a sphere.
The dark matter term uses the actual particle positions in the ΛCDM
run and the analytic enclosed fraction for each Gaussian particle.
Both models subtract the homogeneous density and use the recorded
unit conversions. Positive acceleration points inward.

The first letter in qq, ql, lq and ll denotes the gravity calculation.
The second identifies the evolved gas map. The l force adds the same
CDM contribution to the Newtonian term of either gas map. The q force
uses gas alone. At fixed gas the Newtonian term cancels, so the signed
difference equals the QUMOND additional term minus the CDM contribution.
The interaction column subtracts these two differences. It measures
how much the contrast between gravity models changes with the gas map.
The evolved column compares qq and ll. Both terms were recomputed from
the snapshots and smoothed with the same convention.

We vary the Gaussian width from one to two cells. The rows share
the same realization, and neighbouring radii and widths overlap.
The hybrid combinations do not describe a self-consistent evolution.
The calculation measures the peculiar gravitational field before
galaxies form. It cannot be compared directly with a disc RAR.
