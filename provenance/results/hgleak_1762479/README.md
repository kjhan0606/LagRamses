# Even-force leakage into the 88 arcsec NGC 4414 residual

Grammar 1762479 at 80ab0a43. This research made use of data from WSRT HALOGAS-DR1. No measured velocities or spectra enter. This is an exploratory force test after [selection failed](../hgzjoint_1762312/README.md).

## Ordering and controls

The [calculation](../../tools/hgleak.py) reproduces the [beam test](../hgblur_1762438/README.md) and retains Cartesian accelerations at the H I locations and their reflections. Split each scalar inward field into its mean and half difference across opposite disc locations. Compute the two H I intensity-weighted beam averages separately, then take the opposing bend. The two parts must sum to the result of averaging the full field first. For the mean part this gives the contribution from a point-symmetric field under asymmetric sampling. It includes the gas footprint and pixel geometry as well as the intensity variation. The effect is not uniquely attributable to one of them.

Use a centred NFW halo with dimensionless acceleration profile [ln(1+x) − x/(1+x)]/x², x=R/rs. Normalize the profile to unity at 88 arcsec. Trial scale radii 44, 88, 176 and 352 arcsec bracket the diagnostic radius and do not encode a halo population prior. The fitted amplitude uses only the mean forces on rings 40, 72, 104 and 136 arcsec. The 56, 88 and 120 arcsec rings are omitted from training.

For frozen, fix the comparator M/L at the earlier fit using odd forces on the two training triples. For refit, write the halo least-squares amplitude as an affine function of the stellar coefficient and fit M/L in [0.5,0.7] to the full training bends. Both use the same mean-force constraint. A positive amplitude is required. The target is QUMOND with M/L 0.6. The two models use the same heights. This is a controlled fit to synthetic fields with no cosmological halo constraint.

## Outputs

[Summary](summary.csv) contains fine mesh results and [cases](cases.csv) includes all meshes. Mean_err measures the training mean mismatch. Odd and leak are the RMS of the antisymmetric and symmetric contributions to the omitted bend. Full is the RMS of their vector sum. Ratio is leak divided by odd, and changed counts directions in which adding the symmetric contribution reverses the sign. Order m=3 projects out the first and third harmonics after fitting. Box and spacing compare full vectors as in the beam test. Units are 10⁻¹⁰ m/s² for accelerations. The bends archive keeps odd, leakage and full vectors for each combination.

Pixel fields remain in /gpfs/kjhan/RAR_QUMOND/analysis/hgleak_1762479/pixels.npz, with a retained SHA-256 digest. Mesh-height entries are ordered by Newtonian baryons, QUMOND and unit stellar force, then actual and reflected location, pixel and Cartesian component. The disc coordinates, gas weights and sky transformation are included. This is not a prediction of a spectral cube or a measured rotation curve.

Without angular projection, frozen fine-grid leakage RMS is 0.81–1.64 times the odd RMS and changes 2–4 of 11 signs. Refitting reduces the ratio to 0.34–0.56 and changes one sign. These are norms of components that can cancel, not shares of a positive total. The training mean residuals (0.17–0.41) warrant a fit prioritizing that mean before attributing the effect to realistic halo structure.

Verify with `sha256sum -c artifacts.sha256`.
