# DDO 133 matched-force spectral recovery at the P3 centre

Grammar 1754630 used a381a68. Both gas models share the same total mean radial force at every simulated radius. The spherical model uses the nonnegative shell solution. We verified all intrinsic third harmonics against [the closed-edge comparison](../ddo133_shellflow_1754603/) before synthesizing spectra. The source age is 60 Myr, the profile smoothing is 11 arcsec and M/L is 0.3.

The line calculation interpolates the complete simulated radial and azimuthal velocities onto emitting pixels. It uses the same positive robust H I brightness for both hypotheses, an 8 km/s Gaussian line, and each restoring beam. The output integral follows the corresponding observed moment-zero map. The maximum omitted beam weight outside the simulated interval was 0.00000752. We renormalized the retained weights. The robust tracer is already smoothed. This common-tracer approximation differs from using the evolved density. We checked spectral centroids against the weighted velocity average.

We add noise from four off-source corners of each AH843 cube and fit a constant and harmonics 1, 3 and 5 at six radii. We compare the third harmonic alone with noise-free templates using Euclidean distance. The local comparison projects out a constant and a log-radius slope in each quadrature. The same-age comparison uses 60 Myr for both candidates. The free-age comparison minimizes over 10 to 120 Myr in steps of 10 Myr for each candidate. Every test forces a decision.

| Weighting | Metric | Age choice | QUMOND correct / 144 | Shell correct / 144 |
|---|---|---|---:|---:|
| Natural | Full | Either | 144 | 144 |
| Robust | Full | Either | 144 | 144 |
| Natural | Local | Same | 143 | 142 |
| Natural | Local | Free | 143 | 130 |
| Robust | Local | Same | 132 | 127 |
| Robust | Local | Free | 132 | 86 |

These are conditional injection recoveries with the generating template in the candidate set. The 36 placements per corner overlap and the reductions share visibilities. The counts do not give independent binomial trials. They do not identify the gravity law of DDO 133. The observed galaxy velocity field is excluded.

[Counts by corner](products/scores.csv) · [Recovered harmonic coefficients and retained weights](products/recoveries.npz)
