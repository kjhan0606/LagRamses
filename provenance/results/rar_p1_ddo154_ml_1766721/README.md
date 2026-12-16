# DDO 154 stellar and halo sensitivity on fixed rings

Grammar job 1766721 completed with exit code 0 in 30 seconds. Peak
reported batch memory was 383264 KiB. The job used four requested CPU
cores and wrote no full snapshots or backups. The analysis recomputed
both the Newtonian baryon and QUMOND fields for seven stellar
normalizations at each of two gas scale heights and two periodic grid
sizes. It then evaluated the existing seven-ring contrasts with the
same two photometric halo anchors and two error tables used by the
pilot. The results contain 128 combinations of grid, gas height,
observational error table, halo anchor, covariance, and sensitivity
scenario. The combinations share one galaxy.

The linear Gaussian sensitivity uses the same assumed widths as the
[NGC 7793 study](../rar_p1_joint_ml_1766694/README.md). The stellar
mass-to-light width is 0.1 dex and the halo widths are half the pilot
log-mass span and 0.11 dex in concentration offset. Halo parameters
vary independently of the stellar ratio. The shared-ratio scenario
changes the stellar normalization together in the two models. The
separate-ratio scenario allows two shifts with independent penalties.
The latter is a flexible model-separation calculation, not a claim
that the galaxy has two stellar masses. Geometry, distance, gas shape,
pressure correction, ring selection and the assumed ring error models
remain fixed. The widths are sensitivity choices rather than measured
joint priors.

The following values use the 512-cubed mesh, the SPARC luminosity halo
anchor, and the Iorio pressure-corrected circular-speed errors. The
quantities are model distances, with the squared bend distance divided
by the squared shape distance in the last column. The exponential
covariance assumes a 1 kpc correlation length.

| Gas height (kpc) | Ring errors | Scenario | Shape distance | Bend distance | Squared fraction |
| ---: | --- | --- | ---: | ---: | ---: |
| 0.20 | Independent | Fixed | 5.33282 | 0.56760 | 1.13283% |
| 0.20 | Independent | Shared stellar ratio and halo | 4.12573 | 0.56739 | 1.89129% |
| 0.20 | Independent | Separate ratios and halo | 4.06867 | 0.56739 | 1.94473% |
| 0.20 | Exponential | Fixed | 4.32433 | 0.72062 | 2.77696% |
| 0.20 | Exponential | Shared stellar ratio and halo | 3.59005 | 0.72019 | 4.02431% |
| 0.20 | Exponential | Separate ratios and halo | 3.54935 | 0.72019 | 4.11718% |
| 0.65 | Independent | Fixed | 4.65351 | 0.40072 | 0.74152% |
| 0.65 | Independent | Shared stellar ratio and halo | 3.58415 | 0.40065 | 1.24954% |
| 0.65 | Independent | Separate ratios and halo | 3.53404 | 0.40065 | 1.28522% |
| 0.65 | Exponential | Fixed | 3.76610 | 0.50904 | 1.82695% |
| 0.65 | Exponential | Shared stellar ratio and halo | 3.11385 | 0.50889 | 2.67086% |
| 0.65 | Exponential | Separate ratios and halo | 3.07822 | 0.50889 | 2.73302% |

The increase in the fraction does not indicate increased absolute
bend separation. The added nuisance response reduces the shape
separation more than the bend separation in the tabulated cases.
The ratio gives no statistical preference for either gravity model.
The comparison neither covers a flexible feedback-modified halo nor
marginalizes the full set of baryonic and observational uncertainties.
The full results for both halo anchors and velocity-error tables are in
[results.json](results.json).

The central Newtonian and QUMOND fields reproduce the archived fields
for all four grid and gas-height settings to relative tolerance 1e-8.
Derivatives at 0.005 and 0.01 dex satisfy the tolerance in the analysis.
For each statistic, an independent penalized linear fit reproduces the
distance derived from the effective covariance. The tangent estimate
is tested against the shared-ratio shifts at plus and minus 0.1 dex.
The individual maximum deviations are recorded in results.json.
These checks do not establish full nonlinear marginalization or an
observational error covariance. All staged input and output checksums
passed.
