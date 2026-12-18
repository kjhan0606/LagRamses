# Origin of the fixed-gas vector residual at z ≈ 48.98

Each comparison uses the same gas map for both gravity laws. B is the
Newtonian gas acceleration, L is the Newtonian gas plus CDM acceleration
and Q is the QUMOND acceleration from the gas. We concatenate all vector
components after removing each aperture mean or differencing opposite
pairs as in the [aperture comparison](../peak_inner_increment_1777663/).

Project L and Q separately onto B by least squares, writing L = aB + D
and Q = bB + P. D and P are orthogonal to B in the full sample. D is
the part of the CDM force that a constant multiple of B cannot reproduce.
P plays the same role for the extra QUMOND force. Orthogonality here
concerns the vector pattern across cells. It does not imply a tangential
force at each cell.

For the best nonnegative scale s applied to L,

    ||Q − sL||² = (b − sa)² ||B||² + ||P||² + s² ||D||² − 2s P·D.

The four entries in squared_residual_terms divide these quantities by
||Q||². A negative cross term indicates cancellation. The terms are
correlated and cannot be interpreted as independent causal fractions.
The controls test aligned and opposing patterns. Both runs reproduce
all five archived selections and verify the identity for each convention.

The first two analysis jobs (1777695 and 1777696) stopped during an
archive comparison because a radius-specific lookup replaced the table.
Revision b3398be7 separates the variables. Only the reruns supply results.

## Results

After subtracting each mean vector we quote ||D||/||L|| and ||P||/||Q||
as percentages. Each is normalized to its own total field. The cosine
compares D and P on the zoom. The nested apertures are correlated.

| Cells | Parent ΛCDM | Parent QUMOND | Zoom ΛCDM | Zoom QUMOND | Zoom cosine |
|---|---:|---:|---:|---:|---:|
| 7 | 11.03 | 11.06 | 4.85 | 10.21 | −0.157 |
| 19 | 11.59 | 11.08 | 6.18 | 10.93 | −0.047 |
| 27 | 10.96 | 10.83 | 6.16 | 11.04 | 0.005 |
| 33 | 10.89 | 11.27 | 5.88 | 11.42 | 0.001 |
| 257 | 9.47 | 12.18 | 5.18 | 12.78 | 0.247 |

In the seven-cell zoom sample the normalized squared terms in order
are 0.00000968, 0.01042143, 0.00231482 and +0.00154042. The positive
cross term increases the mismatch. The residual norm is 11.95% of Q.
Using only the three opposite pairs gives 4.37% for ΛCDM and 9.44%
for QUMOND relative to each field. The residual between models after
scaling is 11.49% of Q in this convention.

The seven-cell [parent](../peak_gas_projection_1777703/) cosine is
+0.246. The change in sign and the reduction of the ΛCDM residual in
the zoom show sensitivity to the simulation inputs and resolution.
Both snapshots are analysed on the same 256³ mesh, but their evolved
densities differ. Neither this split nor the full residual establishes
a converged discriminant. The 257-cell aperture also has substantial
[coarse particle mixing](../peak_zoom_coverage_1777650/).
