# Energy-limited alternatives to the circular test signal

Grammar 1756579 (96a11ec5) refits the [steady radial basis](../sparc_flex_1756568/README.md)
at either six radii or all eleven radii including the five midpoints.
We fit circular-target cosine coefficients after convolution. Modes
1, 2 and 3 denote orders (1), (1,3) and (1,3,5). The score is the
Euclidean residual norm divided by the circular target norm in those
coefficients. Each score has its own denominator. These scores do not
use a measured noise model.

The budget limits the azimuthally averaged perturbation kinetic
energy relative to that of the circular perturbation alone,

    ∫ R Σ (U² + V²) dR / (2 ∫ R Σ B² dR).

The factor of two accounts for the angular average of the squared
sine and cosine. This ratio excludes background rotation. The bounds
are illustrative. No physical prior on streaming energy is inferred.
In coordinates made orthonormal under this metric, a singular-value
decomposition gives the least-squares fit. A scalar multiplier enforces
the bound when active. We check stationarity, energy and the residual
on finer quadrature. All 960 cases passed.

| 30 arcsec beam | Energy limit | Order 1 only | Orders 1 and 3 | Orders 1, 3 and 5 |
|---|---:|---:|---:|---:|
| Six radii | 1 | 0.130–0.180 | 0.521–0.548 | 0.524–0.551 |
| Eleven radii | 1 | 0.142–0.165 | 0.564–0.599 | 0.568–0.602 |
| Six radii | 16 | <0.000001 | 0.367–0.399 | 0.378–0.412 |
| Eleven radii | 16 | <0.000001 | 0.545–0.584 | 0.558–0.592 |
| Six radii | 256 | <0.000001 | 0.000004–0.000005 | 0.183–0.199 |
| Eleven radii | 256 | <0.000001 | 0.495–0.543 | 0.540–0.579 |

At this resolution most of the extra discrimination in the eleven-ring
synthetic test comes from retaining the third harmonic. The comparison
depends on the allowed family of flows and on joint errors across radii.
The same tracer and injected pattern determine all six or eleven rings.

[All fits](bounded.csv) · [Ranges for both beams](ranges.csv)
