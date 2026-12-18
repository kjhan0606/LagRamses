# Sensitivity of spatial acceleration differences to zoom resolution

Grammar 1778241 combined the [LCDM](../peak_cut13_filter_1778205/)
and [gas-only](../peak_cut13_filter_1778206/) measurements. The
[plot](sensitivity.pdf) shows a central cube 48 L13 cells across, at
a = 0.01007596192292711. Lines show a separation of 729 physical pc.
Shading encloses measurements at 182, 365, 729 and 1458 pc and does
not describe statistical uncertainty. The horizontal positions are
discrete filter settings. The kernel is proportional to (1−r²/R²)³
inside R and zero outside, normalized to unit sum. Zero denotes no
further filtering after averaging L14 octets.

The upper panels show the rms difference between increments divided
by the L14 rms. The lower panels show how much of the L14 rms survives
smoothing. On the right we subtract the mean increment separately for
each coordinate direction. At a separation of 729 pc, LCDM gives

| Filter support (kpc) | Relative difference, full | Relative difference, residual | Fraction of raw L14 residual rms |
|---:|---:|---:|---:|
| 0 | 10.07% | 12.26% | 1.000 |
| 0.73 | 5.37% | 6.94% | 0.847 |
| 1.46 | 3.05% | 4.34% | 0.683 |
| 2.92 | 1.16% | 2.01% | 0.473 |

Smoothing reduces both the difference between resolutions and the
signal being measured. At the largest radius more than half of the
residual rms is lost at this separation. We cannot infer that small
structures are resolved by looking at the filtered discrepancy alone.
Both particle sampling and mesh spacing change in LCDM. The gas runs
have a [different initial spectrum](../peak_initial_gas_match_1777820/).
Their close agreement across resolutions cannot rank gravity models.

For subsequent force comparisons, report both columns of information
at a fixed physical scale. Check the [paired velocity response](../peak_cut13_velocity_1778257/)
separately. These early increments do not measure galaxy rotation.
