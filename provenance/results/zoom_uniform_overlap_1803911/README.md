# Sensitivity of the initial overlap to a uniform QUMOND gas field

Let p and q be the gas mass fractions of ΛCDM and QUMOND normalized separately over N equal-volume cells in the selected initial region. Write u = 1/N for a uniform reference in every cell. The overlap F(p,q) = Σ min(pᵢ,qᵢ) equals one minus half the sum of absolute mass-fraction differences. The reverse triangle inequality bounds the absolute change from replacing q by u by half of Σ |qᵢ − u|. With qᵢ = (1+δᵢ)/[N(1+mean δ)], the mean absolute deviation is at most the rms deviation. Thus |F(p,q) − F(p,u)| ≤ σ(δ)/[2(1+mean δ)]. The mean and rms refer to the QUMOND initial gas density contrast inside the trace. No independence assumption is needed.

| Group | Upper bound on finest grid (percentage points) | Direct paired minus uniform difference on parent grid (percentage points) |
| --- | ---: | ---: |
| 434 | 0.000198 | −0.00000980 |
| 451 | 0.000885 | +0.00002664 |
| 470 | 0.000473 | +0.00001814 |

The upper bounds are rounded upwards. The direct parent-grid test compares masses aggregated over each set of 4096 finest cells. The script checks the actual parent differences against their own bounds and recovers the total fine-grid mass from its measured mean contrast. The test refers to the phenomenological baryon-only initial fields at redshift 99. It does not predict overlap of collapsed objects. The original particle IDs and cosmology-specific masses are in the [initial registration](../zoom_gas_origins_1803870/).
