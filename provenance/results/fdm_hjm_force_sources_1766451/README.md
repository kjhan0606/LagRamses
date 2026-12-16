# Density sources of the corrected HJM–wave force discrepancy

Grammar job 1766451 read the two-rank base 64 and 128 cubed
snapshots and the archived uniform 256 cubed reference.
The analysis reproduced the registered RMS force-change errors,
completed in 29 s with exit 0, and passed its checksum checks.
No new simulation, snapshot, or backup was needed.

We reconstruct each partial force on the common 128 cubed mesh.
For each comparison we project each partial force on the total
force-change difference in the fine-interface band and divide by
its squared norm. Signed fractions can exceed one or be negative
when the components partly cancel. The spatial and component
projections are two separate partitions.

| Comparison | FDM | Gas | Fine interior | Fine interface | Coarse interface | Coarse exterior |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Base 64 minus uniform | 100.118% | -0.118% | -16.29% | 142.87% | -27.31% | 0.73% |
| Base 128 minus uniform | 99.982% | 0.018% | 30.71% | 51.25% | 18.04% | 0.001% |
| Base 128 minus base 64 | 100.065% | -0.065% | 11.50% | 86.31% | 1.89% | 0.31% |

The HJM–wave force-change error at the finer resolution is
dominated by the wave density. The fine-interface density supplies
the largest signed contribution to the difference between the two
resolutions in the tested region. This localization identifies a
source of the error in the reconstructed force. It leaves the
relative roles of the boundary stencil, the initial wave
reconstruction, and the time coupling to separate tests.
