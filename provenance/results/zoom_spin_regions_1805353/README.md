# Spatial variation of the gas angular momentum response

Grammar 1805353 reproduced all 66 pairs of rms values in the [100
comoving Mpc/h comparison](../zoom_spin_evolved_1805341/). The table
gives ratios with the long waves removed divided by the full result
in QUMOND at z ≈ 48.98. The last column gives the fraction of positions
where the magnitude increases.

| Window | RMS ratio | Trimmed RMS ratio | Leave one octant out | Median paired ratio | Fraction |
| --- | ---: | ---: | ---: | ---: | ---: |
| 434 | 1.513 | 1.412 | 1.474–1.548 | 1.313 | 62.8% |
| 451 | 1.179 | 1.119 | 1.157–1.199 | 1.006 | 50.3% |
| 470 | 1.451 | 1.389 | 1.416–1.501 | 1.274 | 60.8% |

For each comparison we rank the 8192 positions by the larger of the
two magnitudes and discard the top 1% from both samples together.
Separately we partition the box into eight equal cubes and compute
the ratio in each cube and after omitting that cube. We repeat this
test after a periodic translation of one quarter of the box along
each axis. Both partitions share the same Fourier realization.

At both window sizes the final QUMOND rms ratio exceeds unity in
every octant. The same holds for the vector difference between QUMOND
and the matched Newtonian gas control. The ΛCDM rms ratio falls below
unity in every octant. The [site statistics](blocks.csv) also show why
the rms increase cannot be generalized to every location. For window
451, the median of paired ratios is 1.006 while the ratio of separate
medians is 0.983. The shift depends on the distribution of amplitudes.
The partitions test spatial sensitivity within one box. They cannot
estimate the variance across cosmological realizations.
