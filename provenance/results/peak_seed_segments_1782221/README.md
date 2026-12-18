# Initial velocity differences in the central zoom region

Grammar 1782221 measured the calibrated z=99 MUSIC baryon velocities.
Both branches use the same phases and primordial amplitude. The QUMOND
run starts from a baryon-only GR transfer, with no CDM. This test
therefore measures a difference already present before the first force
solve. See [the normalization audit](../peak_reference_ic_1781020/).

We subtract velocities at two grid sites along each Cartesian axis and
take the RMS vector norm over all such pairs inside a fixed central
128³ cube at L14. The centre is (8224, 8224, 8224) in cell coordinates.
The overlapping segments are correlated. These are descriptive statistics.

| Separation in cells | Pairs | Baryon-only RMS (km/s) | LCDM RMS (km/s) | Ratio |
|---:|---:|---:|---:|---:|
| 1 | 6242304 | 0.000580 | 0.23555 | 0.002462 |
| 4 | 6094848 | 0.002320 | 0.82170 | 0.002823 |
| 16 | 5505024 | 0.009279 | 2.51671 | 0.003687 |

[Grammar 1782222](../peak_seed_segments_1782222/) used the older pilot
normalization. At 16 cells its ratio changed from 0.003741 to 0.004040.
The RMS change relative to freely redshifted initial velocity increments
was 9.26 percent for QUMOND and 1.62 percent for LCDM. These changes
include pressure, advection and numerical effects at fixed comoving sites.
They do not isolate a gravity law or predict a disc rotation curve.
In q_change and l_change the generic q_rms field is the numerator for
the indicated branch.

The original pending schedule 1782152/1782153 and 1782173/1782181 was
cancelled before execution. The replacement uses 1782177/1782178 with
1782207/1782208 for the broader comparison. Job 1782224 depends on
1782178 and both segment tests. Check its seed rows against 1782221
before comparing the calibrated evolution with the pilot.
