# A photometry-based halo for NGC 2403

We compare the NGC 2403 rotation curve with two prescribed mass models. The stars and gas have the same density distribution in both models at each stellar mass-to-light ratio (M/L). The Newtonian model adds a spherical NFW dark halo. QUMOND uses the existing three-dimensional field solution with zero imposed external field. The comparison covers the same 64 SPARC radii at a fixed cell width of 0.125 kpc in a 256 kpc periodic box. [Stellar, gas, and force inputs](../ngc2403_fr02_boxes_20261118/README.md)

## Halo calibration

We fix the halo using the NGC 2403 single-disc Kroupa normalization of 0.29 in the 3.6 μm band. The resulting stellar mass is 2.9183 billion solar masses. Dividing by 1.06 places the stellar mass on the Chabrier scale. We invert the central-galaxy relation of Moster et al. at redshift zero using Table 1 and Eq. (2). At the SPARC distance of 3.16 Mpc the resulting total-matter-equivalent mass in a collisionless simulation is 1.5809 × 10¹¹ solar masses within 111.12 kpc. The mean enclosed density is 200 times the critical density for a Hubble constant of 70.4 km/s/Mpc. [Photometric calibration](https://doi.org/10.1088/0004-6256/136/6/2648) · [IMF conversion, Eq. 2](https://doi.org/10.1088/0067-0049/214/2/15) · [Stellar-to-halo mass calibration](https://arxiv.org/pdf/1205.5807)

The WMAP7 concentration relation gives a concentration of 8.4135 for the mass-selected population at redshift zero. We assign a fraction 1 − 0.046/0.272 of the enclosed NFW mass to dark matter and add the computed Newtonian force of the observed disc. The calculation assumes an uncontracted halo and omits a separate diffuse baryonic component. One stellar photometry anchor sets the halo for all four disc M/L scenarios. Changing the disc M/L at a given distance tests the force response with the halo held fixed. [Concentration calibration, Eq. 24 and Table A5](https://arxiv.org/pdf/1411.4001#page=19)

We vary distance and inclination over the catalogued central value and both error endpoints. Distance rescales all physical disc lengths, the physical ring radii, and the anchor stellar mass at fixed angular profile and surface brightness. Inclination changes the deprojection of the observed velocity. We retain the adopted deprojection of the mass map. We also vary stellar mass at fixed halo mass by ±0.15 dex in the forward population relation and concentration at fixed mass by ±0.11 dex. The concentration offset uses the scatter reported by Dutton and Macciò as a sensitivity scale. Every choice applies coherently to all radii. The extrema summarize this parameter grid. Probabilistic inference would also require a halo mass prior, the selection function, and observational covariance. [Concentration scatter](https://arxiv.org/pdf/1402.7073) · [All parameter combinations](scenarios.csv)

## Velocity and acceleration residuals

The mean velocity residual is the unweighted mean of model minus observed speed, in km/s. The radial intervals contain 32, 10, and 22 measurements. The table gives the NFW and QUMOND means in each interval at the nominal distance, inclination, and halo parameters.

| M/L | NFW 1.06–5 kpc | QUMOND 1.06–5 kpc | NFW 5–10 kpc | QUMOND 5–10 kpc | NFW 10–20.87 kpc | QUMOND 10–20.87 kpc |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.29 | −26.46 | −20.95 | −37.02 | −24.87 | −39.79 | −19.44 |
| 0.41 | −18.86 | −11.07 | −32.64 | −17.04 | −37.85 | −14.93 |
| 0.50 | −13.61 | −4.72 | −29.49 | −11.86 | −36.43 | −11.80 |
| 0.70 | −2.95 | +7.41 | −22.85 | −1.82 | −33.34 | −5.46 |

At M/L = 0.7 the full NFW grid gives outer mean residuals between −46.41 and −19.26 km/s. The QUMOND geometry grid gives −12.57 to +1.01 km/s. In the same outer interval the nominal mean logarithmic acceleration residuals are −0.251 dex for NFW and −0.036 dex for QUMOND. The plot shows measured velocity errors in grey and the NFW population-relation sensitivity at the nominal geometry in blue. The lower panels show the nominal acceleration residuals against the computed baryonic acceleration. [Comparison figure](comparison.pdf) · [Regional results](zones.csv) · [Individual radii](rings.csv)

The last ring has a speed of 134.0 ± 3.12 km/s at 20.87 kpc. For a spherical dark halo the required mass inside the ring equals the radius times the difference of the squared observed and Newtonian baryonic speeds divided by the gravitational constant. At M/L = 0.7 the required dark mass is 7.44 × 10¹⁰ solar masses. The halo calibrated from photometry supplies 3.27 × 10¹⁰ solar masses. Imposing the adopted median concentration relation and fitting this single ring gives a total-matter-equivalent halo mass of 7.90 × 10¹¹ solar masses. Only the enclosed mass follows directly from the circular-speed decomposition. Extrapolation to the halo radius depends on the assumed density profile. The kinematic estimate enters none of the predictions. [Enclosed masses and speed-error sensitivity](endpoint_mass.csv)

Grammar jobs 1324384 and 1324385 completed the comparison. The first job used revision `df4ef0f`. The second used revision `7f3c61c` and added the outer-ring mass calculation. The halo parameters, radial predictions, regional statistics, and scenario tables agree byte for byte across both runs. [Result checksums](results.sha256)

## Local acceleration contrasts

We used the archived fields to test whether this galaxy can distinguish the local radial structure of the two predictions. At each interior ring we subtract the line through its two neighboring samples in `log10(R)` from `log10(g)` at the center. The neighbors are one, two, or four rings away on each side. This removes a common acceleration scale and any local power law. The same linear contrast acts on the observed, Newtonian baryonic, QUMOND, and Newtonian-plus-NFW curves. A test on irregular radii recovered an injected central contrast of 0.04 dex and removed a pure power law to floating-point precision. [Analysis script](../../tools/ngc2403_radial_contrast.py)

We propagated the catalogue velocity errors by linearizing `log10(g_obs) = 2 log10(V_obs) − log10(R) + constant` and adding the three ring contributions in quadrature. The resulting error is a benchmark for a single window using diagonal errors. Adjacent windows share observations, and the catalogue errors provide no radial covariance for this analysis. The same 64 radii enter all four M/L cases.

| Ring stride per side | Median full span (kpc) | Median catalogue-based error (dex) | RMS QUMOND–NFW contrast across windows (dex), range over M/L |
| --- | ---: | ---: | ---: |
| 1 | 0.99 | 0.0207 | 0.00019–0.00048 |
| 2 | 1.98 | 0.0197 | 0.00055–0.00145 |
| 4 | 3.36 | 0.0199 | 0.00120–0.00357 |

At M/L = 0.5 and 0.7 every window has a model separation below its individual diagonal-error benchmark. Across all four M/L cases, only the 6.46 kpc center at M/L = 0.29 and stride 2 exceeds that benchmark. At M/L = 0.5 and 0.7, increasing the box from 192 to 256 kpc changes the QUMOND contrast by at most 0.000039 dex at fixed 0.125 kpc cell width. This comparison uses a fixed spherical halo and the adopted smooth gas profile. Sensitivity to live halo response and unresolved baryonic structure remains open. [All cases and input hashes](radial_contrast.json)

NGC 2403 remains a useful pilot for the absolute velocity normalization and radial force convergence. For the local feature test, these results favor prioritizing galaxies with better resolved baryonic features. This is consistent with the mock tests of Ko et al., which identify baryonic feature resolution as a limit on the test of Renzo's rule. [Ko et al.](https://doi.org/10.1093/mnras/staf2004)

At the reported 15 kpc outer-arm feature, a comparison on matched angular radii gives +0.0404 dex for the THINGS acceleration contrast and +0.0023 dex for SPARC. With a 2 kpc offset on either side, the nominal QUMOND–NFW separation is 0.0021 dex at M/L = 0.5. [Published velocity curves, propagated errors, and three-pilot comparison](../rar_pilot_local_contrasts_20261203/README.md)

The calculation reads only the two checksum-verified archived CSV files. To reproduce it, run

```sh
python provenance/tools/ngc2403_radial_contrast.py NEW_RADIAL_CONTRAST.json
```

## Joint shape comparison on the 64 SPARC rings

The three strides above give 178 overlapping contrasts from 64 measurements. A change of speed normalization or a constant change of slope in log radius leaves every contrast unchanged. The stride-one triplets already span the other 62 independent dimensions. Thus one can combine weak features, but counting 178 independent measurements would misstate the precision.

We specified a retrospective pilot comparison at 3.16 Mpc for the four archived stellar M/L choices and the nine photometric halo mass and concentration choices. The whole-curve test removes one normalization and one slope in log radius over 1.06–20.87 kpc. To ask what nearby rings contribute, we also remove an independent normalization and slope within each 2 or 4 kpc bin. We repeat with the bin edges shifted by half a bin. A bin with fewer than three rings contributes no shape information. Separate unshifted-bin results for the nominal halo locate the informative radii.

Let $y=2\log_{10} V-\log_{10} R$, with linearized marginal error $s_i=2\sigma_{V,i}/(V_i\ln 10)$. For contrast matrix $W$ and ring covariance $C$, the expected squared separation between two fixed shapes is

\[
D^2=(W\delta)^T(WCW^T)^+(W\delta),\qquad \delta=y_{\rm QUMOND}-y_{\rm NFW}.
\]

The superscript $+$ denotes the pseudoinverse. We propagate a diagonal ring covariance and two sensitivity cases with fixed marginals and correlations $0.5\delta_{ij}+0.5\exp[-|R_i-R_j|/\ell]$ for $\ell=0.5,2$ kpc. The latter are assumed error models. Under a fixed Gaussian covariance, $D$ measures the separation in standard deviations along the optimal contrast of the two predictions. The table also reports the squared residual of each prediction against the observed curve in the same coordinates. The different M/L values, halo choices, bin offsets and covariance cases describe one galaxy.

A second calculation uses ringwise error bounds without assigning them a joint probability. Around each predicted profile, allow a deviation of $t s_i$ at each ring and a free affine function of log radius in each bin. For a triplet $i<j<k$ within a bin, let $w=\ln(R_j/R_i)/\ln(R_k/R_i)$. The smallest $t$ at which both profiles allow a common observed curve is the maximum over all allowed triplets of

\[
\frac{|\delta_j-(1-w)\delta_i-w\delta_k|}
{2[(1-w)s_i+s_j+ws_k]}.
\]

Each ring imposes a strip on the intercept and slope of the difference between the two affine functions. A line can meet all strips if and only if it can meet every triple. The factor of two allows each model the same error half-width. A value above one gives disjoint quoted-error boxes under these assumptions. A value below one allows overlap for at least one possible curve. The output includes the three radii that attain this limit. Field and halo uncertainties beyond the stated cases still require separate physical tests.

The software regression compares the joint calculation to a direct generalized least-squares fit on the original rings and the error-box calculation to a linear program. The Grammar job reads two checksummed tables and writes a CSV without RAMSES snapshots. [Analysis](../../tools/ngc2403_joint_shape.py) · [Regression](../../tools/test_ngc2403_joint_shape.py) · [Grammar job](../../tools/ngc2403_joint_shape.sbatch)

Grammar job 1607059 completed the joint comparison. The nominal model separation falls below one unit of the assumed errors for every 2 and 4 kpc partition at stellar M/L of 0.5 and 0.7 under all three ring covariance assumptions. [Measured separations and tests against the SPARC curve](../ngc2403_joint_shape_1607059/README.md)

### Disc mass sensitivity test

The separate ngc2403_mass_link.sbatch job takes a full Git revision.
It keeps the archived fields at each disc M/L and varies the stellar
mass used to infer the NFW halo. The control uses the Kroupa mass
divided by 1.06. The two alternatives use the disc mass directly or
divide it by 1.06 as a sensitivity check. Neither choice establishes
an IMF conversion for the disc. The script checks the original signed
bend differences and 22-ring outer bounds before writing results.
Crossings use sign brackets and exact nodes at nominal geometry and
three stellar offsets. A missing crossing cannot exclude tangencies.
The maximum signed outer residual applies to the NFW prediction over
the Paper I Appendix B parameter ranges. It is not a confidence limit.

For each fixed disc, outer_zero_threshold inverts the maximum signed
mean residual over the same distance, inclination, stellar offset and
concentration ranges. Search the halo calibration mass at 3.16 Mpc
from 2.75e9 to 5e10 solar masses. The lower end includes the original
Kroupa/1.06 anchor. The radius checks of Appendix B at the lower end
suffice throughout. R200 grows with mass and the adopted concentration
has logarithmic slope below 0.29, so c/R200 decreases. The endpoint
residual therefore increases continuously with the calibration mass.
A zero identifies the first mass in this interval that can remove the
mean deficit. This uses observed speeds and cannot serve as an independent
halo prior. It neither rescales the disc nor fits the full curve.
The bend at this endpoint is evaluated separately from the nominal
geometry crossings. No simultaneous match is assumed.

### Simultaneous agreement with two observed summaries

For a fixed model and geometry, allow every observed speed a separate
fractional shift of magnitude at most t. The six bend rings and 22 outer
rings are disjoint. The minimum common t is the larger of the two
individual requirements. On the outer rings the same fractional shift
on all speeds reaches the required mean. On the bend rings the weights
w sum to zero. Shifting each speed by t times the sign of its weight
changes the contrast by 2 sum(abs(w)) atanh(t) / ln(10) dex. Reversing
the shifts reverses the sign. The stored shifts reconstruct the signed
model minus observed contrast, including the factor of two from V squared.

For QUMOND the contrast is invariant under the adopted geometry changes.
The outer model to observation ratio increases with both distance and
inclination. Search along the diagonal between the extreme geometries
to attain the smallest absolute outer shift. For NFW the maximal ratio
from Appendix B bounds the required fractional decrease from below if
the maximum ratio is below one. Otherwise use zero as a lower bound.
The smallest recorded feasible fraction supplies an upper bound.
Only coincident bounds within 1e-12 establish the minimum at numerical
precision. Every feasible case uses one geometry and one model across
all 28 rings. The shifts are deterministic sensitivity tests. They
neither encode a covariance nor require agreement at each radius.
