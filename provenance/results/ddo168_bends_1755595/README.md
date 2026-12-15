# Centre choice changes the inferred DDO 168 H I bend

Grammar 1755595 at b58efac reads the hash-checked [H I force table](../ddo168_force_1755584/README.md). At 1.24, 2.06 and 2.89 kpc we take log10 of the inward H I acceleration and subtract the radial linear interpolant between the endpoints from the middle value. Positive values indicate an excess. We verified cancellation of the flux normalization in each triplet. All 864 configurations pair the same beam, aperture size, position angle, inclination and softening across both [catalogue centres](../rar_feature_sample_20261203/centres.csv) and both weightings. The aperture follows the selected centre.

| Single change | Median absolute shift (dex) | Sign changes out of 864 |
|---|---:|---:|
| Weighting at SPARC centre | 0.00486 | 77 |
| Weighting at LITTLE THINGS centre | 0.00392 | 60 |
| Centre at natural weighting | 0.01802 | 274 |
| Centre at robust weighting | 0.01899 | 321 |

The two centre prescriptions change the inferred contrast more than switching map weights in this grid by median absolute shift. Small contrasts can cross zero with a small perturbation. Counts are descriptive, with correlated and deliberately varied configurations. They give no posterior probability. In the summary, max_relative is the largest absolute fractional force change across the three rings after aperture normalization within each configuration.

Keep DDO 168 for development. Check the stellar centre and astrometry independently of observed velocities, then propagate plausible offsets before ranking any gravity predictions. H I alone cannot establish a signal in total baryonic acceleration or the observed rotation curve.

[Summary](products/summary.csv) · [Counts](products/counts.txt) · [Paired contrasts](products/bends.csv)
