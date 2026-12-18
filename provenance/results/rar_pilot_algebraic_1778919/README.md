# Local rotation-curve structure at similar baryonic accelerations

Grammar 1778919 uses revision 64865f05. The archived six-ring weights remove a quadratic in log radius from log acceleration. The two central radii agree in log baryonic acceleration to within 0.05 dex (also 0.03 for the tighter NGC 7793 subset). Each pair uses the same weights for every model and observation. The scalar prescription applies the simple MOND function to the radial Newtonian acceleration. Q uses the computed QUMOND field. N adds a fixed spherical NFW halo to the baryonic model. The halo stays fixed across all radii in each comparison.

In pairs.csv the case gives stellar M/L for NGC 2403, gas scale height in kpc for DDO 154 and matching tolerance in dex for NGC 7793. Radii are in kpc. The offset is outer minus inner in dex. The field contrasts and their differences are in dex. The script checks the Q and N projections against the archived values and checks the DDO 154 fields against the original mesh results.

The distances in joint.csv use the norm of the difference after whitening by the propagated velocity errors. QN and AN compare Q and the scalar estimate A to each assigned halo. Increased counts the assignments with QN > AN. The obs columns give distances to observations. report.txt gives the Q to A distance. Each shared ring contributes a single error. For ell = 0 the input errors are independent. For positive ell in kpc half the variance follows an exponential spatial correlation and half is independent. The covariance after projection can be singular. Six H-alpha pairs in NGC 7793 span five independent directions. The script checks the projected residuals and compares the Q to A distance against a covariance pseudoinverse.

These are pilot diagnostics. The correlations are sensitivity tests. The distances omit uncertainties in the baryonic source, geometry and halo assignment. They do not give a detection significance. Neither the nested selections, the different assumed heights and M/L values, nor the alternative velocity reductions are independent samples. The NFW curves are proxies for the halo contribution. A cosmological comparison requires the hydrodynamic zoom predictions.

## Dependence on the DDO 154 velocity data

For the same seven rings (120 to 300 arcsec) and two contrasts, the Q to N distances with independent ring errors are as follows.

| Velocity data | 0.20 kpc | 0.65 kpc |
|---|---:|---:|
| CB1989 | 3.00–3.55 | 2.10–2.49 |
| Iorio rotation | 0.49–0.59 | 0.34–0.41 |
| Iorio circular | 0.52–0.62 | 0.36–0.43 |

The model contrasts are unchanged. The adopted speed and its quoted error set the propagated uncertainty in log acceleration. The change between data sets exceeds the effect of pressure support within the Iorio data. At 0.65 kpc the Iorio circular speeds give an observed distance of 0.252 to Q and 0.226–0.278 to N. The ranking depends on the halo assignment. All 18 assignments give a larger separation from Q than from A for both heights and all three correlation choices. A scalar approximation would therefore underestimate the predicted separation in this pilot. The CB1989 result alone cannot justify a robust preference. See the [Iorio table and source information](../ddo154_observed_1778230/README.md).

NGC 2403 and NGC 7793 have Q to N distances below 0.47 for all tested choices. Use independent kinematic reductions and their error covariance to assess the sensitivity of any follow-up sample before testing model preference.
