# Uniform-grid control for zoom force comparisons

Grammar 1777544 read the 256³ QUMOND gas snapshot from 1774530 at
a = 0.020007157295233967. Let x collect the three components of the
saved acceleration and y the independent periodic FFT result for the
same density. We compute s = (x·y)/(y·y) and e = ||x − sy||/||y||.
The squared relative difference is (s − 1)² + e². The residual e
includes all spatial variations that one global factor cannot remove.

| Sample | s − 1 | e |
|---|---:|---:|
| Box | 4.9 × 10⁻¹⁵ | 1.32 × 10⁻¹⁴ |
| Radius 2 base cells | 7.17 × 10⁻¹⁴ | 3.44 × 10⁻¹³ |
| Radius 4 base cells | −1.98 × 10⁻¹⁴ | 1.68 × 10⁻¹³ |

The spheres use distances between cell centres and include their outer
shell. We subtract the mean acceleration independently within each
sphere. The box comparison uses the full accelerations.

The uniform control checks units, indexing and the discrete force law.
For a zoom we average leaf forces by volume and compare with a fresh
solve on the averaged density of that same snapshot. Nonlinearity and
the change of spatial resolution both contribute to that difference.
This control alone cannot measure AMR errors or establish convergence
at galactic radii.
