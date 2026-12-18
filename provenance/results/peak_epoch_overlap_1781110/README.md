# Do the two pilot parents put dense gas in the same places?

Grammar 1781110 read the [baryon-only QUMOND](../peak_parent_qepoch_minmod_1774530/)
and [LCDM](../peak_parent_lepoch_1780511/) pilot snapshots at
a = 0.020007157295234. We smoothed the gas contrast with a periodic
Gaussian of width one grid cell (0.390625 comoving Mpc/h). The
threshold is the 99th percentile of each field separately. Each
selected set contains 167773 cells out of 256³.

| Epoch | Q threshold | LCDM threshold | Intersection | Intersection / one set |
|---|---:|---:|---:|---:|
| z = 99 | 0.001850 | 0.058683 | 6279 | 3.74% |
| z = 48.9821 | 0.013977 | 0.141989 | 7206 | 4.30% |

This is a spatial overlap at fixed coordinates. The cells are strongly
correlated and come from one realization. Neither the change in overlap
nor a comparison with an independent-cell model gives a significance
estimate. Even the final thresholds are small density contrasts.

At the 54 original Q peak positions the smoothed gas contrast grew in
32 locations in QUMOND and 23 in LCDM, with 16 in common.
At the 13610 LCDM peaks all locations grew in LCDM and 6975 in Q.
The 8192 random positions give 4158 and 3861 increases in Q and LCDM
respectively. These groups reflect different selection criteria.
The sign-agreement statistic compares an initial translating aperture
rate with the subsequent change at fixed coordinates. It cannot
follow an individual fluid element.

The original parent inputs have the pilot amplitude and velocity
conversion. The Q solver also predates the common limited flux. Use
1781118 and 1781117 to compare calibrations at fixed solver settings.
The overlap supports separate target searches followed by Lagrangian
tracing and a buffered union when matching is feasible. It does not
measure galaxy survival, halo correspondence or the disc RAR.
