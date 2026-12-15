# Sensitivity to H I imaging in NGC 1744

Grammar 1757860 at 944b1295 uses the [two H I reductions](../ngc1744_disc_1751472/README.md) and [54 histories per law and grid](../ngc1744_extended_1757797/README.md). The [analysis](../../tools/ngc1744_reductions.py) changes only the morphology target. It keeps the fine gravity source, the tracer evolution and the synthetic velocity projection fixed. Galaxy velocities remain withheld.

Compare the native r10_t00 measurements with r00_t00 convolved to r10_t00 using the difference of Gaussian beam covariances in the disc plane. Sample the smoothed field at the same masked r10_t00 pixel centres. Pixels outside the fine source mask contribute zero without any position-dependent renormalization. A constant kernel factor cancels in each normalized mass moment. Check five versus six Gaussian widths to absolute tolerance 1e-5 in each complex moment. Both maps supply signed masses and a nonnegative reconstruction that preserves signed annular sums. The native nonnegative target must reproduce the earlier selected gaps.

For each target use twice the normalized complex m=2 mass moment in each of six annuli. The distance between targets is the RMS modulus over the six annuli. The largest measured distance from the native nonnegative target defines a sensitivity radius. It is not a confidence interval. The two maps share data, and changes in the potential, geometry, noise and model inadequacy could produce additional uncertainty.

## Conservative sensitivity calculation

Let b be the original best history, j a challenger, and e their respective distances to the original target. A perturbed target must move by at least

    (e_j² − e_b²) / (2 distance(j,b))

for j to tie or beat b, by subtracting squared distances and applying Cauchy–Schwarz. Retain duplicates and every candidate satisfying this necessary condition within the sensitivity radius. Pairing all retained candidates independently includes combinations that a single common target may never select. The resulting range encloses the possible third harmonic gaps for the fixed finite library. A small lower bound alone cannot demonstrate an attainable degeneracy.

## Results

The target shift is 0.00392021 in dimensionless quadrupole RMS. The signed and nonnegative maps give identical moments within each reduction in these apertures. The four processing choices therefore yield only two distinct targets. All grid and map choices select 60 Myr for QUMOND and 110 Myr for NFW at pattern speed 10 km/s/kpc.

| Gravity grid | Selected third RMS | Conservative range | Selected C1 shape RMS |
|---|---:|---:|---:|
| Base | 1.02148 | 1.01495–1.02148 | 0.12434 |
| Fine | 1.04005 | 1.03411–1.04005 | 0.13701 |
| Wide | 1.02257 | 1.01625–1.02257 | 0.12791 |

Velocity gaps in km/s. At the measured shift radius the only additional candidate on each grid is the 100 Myr NFW history at speed 10. Changing only the density target cannot change the velocities for a fixed selected pair. On the fine grid the QUMOND and NFW density errors are 0.06145 and 0.07371 with the native map and 0.05863 and 0.07108 with the smoothed map. Both errors greatly exceed the map shift. The sensitivity radius does not cover the discrepancy between the idealized dynamics and the observed density. Test changes to the source and gas dynamics before drawing conclusions about the detectability of the velocity gap.

[Targets](products/targets.csv) · [Selected pairs](products/selected.csv) · [Thresholds](products/limits.csv) · [Bounds](products/bounds.csv)
