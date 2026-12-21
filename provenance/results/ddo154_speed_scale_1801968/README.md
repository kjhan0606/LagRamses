# Can a single speed multiplier match the DDO 154 rotation curves?

We used all 13 Iorio et al. rings from 120 to 300 arcsec (2.35–5.88 kpc for a distance of 4.04 Mpc). The comparison uses pressure-corrected circular speeds and their published errors. The common stellar and gas disc has stellar M/L of 0.5 and an exponential gas scale height of 0.20 kpc. Both modified-gravity branches have zero twin mass. We added a spherical NFW halo to the Newtonian baryonic acceleration on each grid. Two photometric stellar-mass estimates and nine population-relation settings per estimate determine the halo parameters independently of the rotation curve. [Observations](../ddo154_observed_1778230/README.md) · [Mass profiles and NFW parameters](../ddo154_photometric_halo_20261203/README.md)

For a model speed x and reference speed y, each ring gives an interval of speed multipliers A satisfying |A x − y| ≤ t σ, where σ is the reported circular-speed uncertainty. The smallest t with a common intersection measures the shape discrepancy. We also compute t with A fixed at unity. A linear programme independently verifies each free-scale solution. The multiplier merely describes a change in speed normalization. A change to stellar M/L would require recalculating the radial force. The error widths provide a reference scale. They do not specify a joint confidence region.

| Scaled model and reference, 40 kpc box with 128³ cells | Fixed-scale maximum (error widths) | Free-scale maximum (error widths) | Speed multiplier |
|---|---:|---:|---:|
| Rational BIMOND against QUMOND | 0.667 | 0.107 | 0.9810 |
| NFW plus baryons against QUMOND, nominal SPARC anchor | 3.545 | 2.649 | 0.9622 |
| QUMOND against observed circular speeds | 4.142 | 2.359 | 1.0628 |
| Rational BIMOND against observed circular speeds | 3.525 | 2.263 | 1.0435 |
| NFW plus baryons against observed circular speeds, nominal SPARC anchor | 2.836 | 2.038 | 1.0254 |

For QUMOND against the data on this grid, the limiting rings lie at 180 and 300 arcsec. Increasing all speeds reduces the deficit at 180 arcsec and increases the excess at 300 arcsec. For the nominal NFW halo against QUMOND, the limiting rings are the innermost and outermost of the 13. This pair measures a difference in the overall rise of the curves. It does not identify a local feature as its cause.

Across the three completed grids the rational BIMOND and QUMOND predictions differ by at most 0.049–0.107 error widths after a speed rescaling. For NFW against QUMOND the corresponding range over all grids and 18 halo assignments is 1.792–3.400. Every range describes conditional model predictions for this one pilot galaxy. The H I mass and kinematic profiles share an observational data source. Distance, inclination, thickness, radial error covariance, and uncertainties in the baryon mass distribution are not marginalized. The NFW reference uses an analytic halo. All force comparisons use finite periodic boxes.

Grammar job 1801968 produced the archived tables. Follow-up job 1801969 repeats the same calculation with the two additional 256³ fields after job 1801791 succeeds. [All ring speeds](rings.csv) · [All comparisons and limiting radii](scores.csv)

[Rotation curves and normalized residuals (PDF)](ddo154_speed_scale.pdf) · [PNG](ddo154_speed_scale.png). Grammar job 1801976 drew the 40 kpc, 128³ comparison. The top panel uses the unscaled model predictions. The lower panel uses each model's own optimum speed multiplier against the same observed profile. The shaded band spans one quoted circular-speed error on either side of zero.
