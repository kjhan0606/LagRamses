# DDO 154 pressure balance in velocity units

Grammar 1753449 and 1753453 reused the [balance fields](../ddo154_balance_1751317/README.md) from eight settings. No new fields or snapshots were written. Each fit shares 21 rotation speeds and 21 projected widths across 14 pressure windows. It assumes a stationary layer, equal in-plane dispersions, a free radial variance at each ring and vertical equilibrium at inclination 67.9 degrees. The two prescribed NFW profiles use different photometric assignments. All three models use the same prescribed baryons within a setting.

The [first job](../ddo154_split_1753449/split.csv) reproduced all 24 earlier variable-anisotropy minima within 1e-7 absolute tolerance. It then enlarged only one set of squared-speed intervals, keeping the other at its quoted bounds. The largest numerical constraint or dual discrepancy across 72 fits was below 6e-9. Dilation of a squared interval cannot be interpreted as a number of standard deviations.

The [second job](split.csv) instead adds a uniform allowance in km/s to the quoted half-widths before squaring. Each ring can use either sign and any amount within the enlarged interval. A common allowance is not a common offset. Values below give the ranges across four grids, rounded to 0.01 km/s.

| Height (kpc) | Gravity | Both | Rotation only | Width only |
| --- | --- | ---: | ---: | ---: |
| 0.20 | QUMOND | 0.98–1.08 | 1.78–1.93 | 3.10–3.55 |
| 0.20 | SPARC NFW | 0.49–0.50 | 0.87–0.88 | 1.33–1.36 |
| 0.20 | Zhang NFW | 2.72–2.73 | 4.58–4.60 | 12.03–12.08 |
| 0.65 | QUMOND | 1.59–1.67 | 2.54–2.63 | 12.57–13.10 |
| 0.65 | SPARC NFW | 0.87–0.87 | 1.44–1.45 | 2.67–2.70 |
| 0.65 | Zhang NFW | 3.18–3.18 | 5.18–5.20 | 15.89–15.92 |

Each bracket is narrower than 0.0001 km/s. The CSV gives feasible upper endpoints. In [witness.json](witness.json) the lower endpoint has a separating vector y with L1 norm at most one. For the pressure equations A x = b in squared observable speeds the minimum of y·(A x − b) on the allowed box is strictly positive there. Upper endpoints include explicit speeds with window residuals below 1e-6 in squared velocity units. The two original input manifests were checked on Grammar.

Allowing extra rotation error is more effective than allowing the same extra width error in every setting. This identifies a priority for checking the rotation extraction and gas geometry. It does not establish which observable is biased. The large thick-layer width-only allowances stretch the local equilibrium interpretation. The fixed NFW assignments bracket QUMOND in required allowance. A freely fitted spherical halo already passes the original intervals with free anisotropy. These conditional tests do not rank cosmologies or account for correlated observational systematics.
