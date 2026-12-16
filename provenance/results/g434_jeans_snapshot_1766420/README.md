# Gas mass and volume below the reference Jeans sampling thresholds

Grammar job 1766420 read the common Group 434 checkpoints at \(z=94.521516\)
and wrote no new simulation dumps. The calculation reproduced the earlier
[Jeans profiles](../g434_jeans_snapshot_1765520/README.md), including the
leaf counts, densest-cell locations, and volume fractions below four cells.
The new fractions use AMR leaf volumes and gas masses inside the original
zoom mask. The length is the gas-only Newtonian Jeans reference
\(\lambda_J=\sqrt{\pi c_s^2/(G\rho_{\rm gas})}\).

| Reference \(\lambda_J/\Delta x\) | ΛCDM gas mass (%) | ΛCDM volume (%) | QUMOND gas mass (%) | QUMOND volume (%) |
| --- | ---: | ---: | ---: | ---: |
| Below 4 | 7.2137 | 7.3164 | 12.4828 | 12.4828 |
| Below 8 | >99.99999 | >99.99999 | 100 | 100 |
| Below 16 | 100 | 100 | 100 | 100 |

Each run has zero gas mass above or at \(n_H=1\,{\rm cm}^{-3}\). The
fractions compare sampling of the same gas pressure scale across two
prescribed histories. Collapse in QUMOND and collapse in gas coupled to
live CDM require direct refinement convergence tests.

Jobs 1766422, 1766424, and 1766425 repeat the analysis near \(z=86\),
\(z=65.7\), and \(z=49\) after the respective common-redshift snapshot
pairs pass verification. Each uses one CPU, 6 GiB, and at most 15 minutes.
