# Separating flaring in the gravity field and in projected H I

Use the [matched-mean-height fields](../ddflare_1763313/README.md) at 1024 cells and the [pilot moment calculation](../ddmock_1762644/README.md). Each stellar normalization supplies four noiseless combinations of fixed or flaring gravity and fixed or flaring emission geometry. The baseline uses constant thickness in both. Use the same QUMOND speed at every height, a fixed pressure correction and dispersion, and the original inclination, sky footprint, two beams and two channel windows. Published pilot speeds are checked for input consistency. Synthetic circular speeds supply the velocity field.

The [projection](../../tools/ddflareproj.py) spreads flux and first moment along the projected minor axis before beam convolution. Each emitting location uses its own exponential scale height evaluated at its original cylindrical radius. Integrate the kernel over pixels and allow emission beyond the field to leave it. With constant height, compare all layers with the original convolution truncated at 18 scale heights, allowing a peak difference of three parts in 10⁸ relative to the input image peak.

Refit the seven rotation rings and restore the pressure term. In the [ring table](rings.csv), force and projection columns each change one effect relative to the baseline. Joint changes both. Interaction subtracts the sum of the two separate changes from the joint change before taking the RMS. The [summary](summary.csv) reports km/s RMS and signed shifts in the projected logarithmic speed slope.

## Results

Grammar 1763342 at d56011a4. Across the three stellar normalizations, two beams and two windows the force change reduces the fitted slope by 0.0252–0.0325. The geometry change alone increases it by 0.0056–0.0091. Jointly the slope falls by 0.0166–0.0267. All twelve settings show partial cancellation.

| Mass | Force RMS | Projection RMS | Joint RMS | Joint slope shift |
| --- | ---: | ---: | ---: | ---: |
| SPARC | 0.571–0.574 | 0.243–0.249 | 0.324–0.330 | −0.0169 to −0.0166 |
| KINGFISH | 0.620–0.622 | 0.190–0.195 | 0.429–0.433 | −0.0248 to −0.0246 |
| Zhang | 0.631–0.633 | 0.178–0.182 | 0.453–0.457 | −0.0267 to −0.0266 |

The interaction RMS is below 0.014 km/s. The RMS columns cannot be added as signed quantities. All twelve cases share the assumed flaring law. Its actual shape, vertical velocity gradients and motion outside circular orbits remain uncertain. This experiment does not test halo discrimination with noise.

Verify with `sha256sum -c artifacts.sha256`.
