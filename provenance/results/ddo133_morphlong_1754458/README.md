# Can H I morphology constrain the DDO 133 response history?

Grammar 1754458 used 8eca680. The extended run reproduced 312 [closed-boundary residuals](../ddo133_morphcheck_1754437/) through 120 Myr to within 1e−11. We kept forcing modes 1–5, continued through 240 Myr in 10 Myr samples, and repeated the comparison with equilibrium reservoirs. In scores.csv, full denotes closed boundaries and reservoir denotes the exchanging edges.

| Field | Beam | Closed minimum (Myr) | Exchange minimum (Myr) | Residual / initial at minima |
|---|---|---:|---:|---:|
| QUMOND | Natural | 90 | 90 | 0.546–0.550 |
| QUMOND | Robust | 110 | 120 | 0.510–0.521 |
| DC14 | Natural | 130 | 140–150 | 0.690–0.714 |
| DC14 | Robust | 130 | 140 | 0.734–0.753 |

These are grid minima across two smoothing widths and boundary choices. QUMOND modes 2 and 4 alone prefer 60 Myr in all eight combinations. The combined score therefore does not provide a common clock for all modes. Changing the adopted centre strongly changes the observed [dipole](../ddo133_parity_1754407/).

The tracer does not update the imposed field as its density evolves. The robust map enters the imposed field, and natural and robust reductions share data. The experiment uses one halo, fixed geometry and a single pattern speed. A lower residual here cannot identify the gravity law or provide an independent prior on age. Carry these sensitivities into velocity forecasts without selecting a single response age.

[Scores](products/scores.csv) · [Model coefficients](products/coeff.csv)
