# Density sources of the residual FDM force discrepancy

Grammar job 1766284 completed in 30 seconds with exit 0. It uses the
density-only uniform 256 cubed control from job 1766280 and the registered
base-128 native and composite AMR snapshots. The source moments and
Poisson forces use the common 128 cubed diagnostic mesh. The input and
artifact checksums passed. No new snapshots or backups were written.

For each model we subtract the initial force from the final force
before comparing with the uniform control. For each source partition
we take the signed inner product between the force from that partition
and the total force discrepancy in the chosen region. Dividing by the
squared norm of the total discrepancy makes the partitions sum to
one. The statistic allows partial cancellation and does not measure
a fraction of independent variance. Splitting by density species and
splitting by location are separate decompositions.

| Contribution to the evolved fine-side interface discrepancy | Native AMR | Composite AMR |
| --- | ---: | ---: |
| Total RMS discrepancy relative to final uniform force | 8.642% | 5.117% |
| FDM density projection | 90.08% | 83.21% |
| Gas density projection | 9.92% | 16.79% |
| Fine interior density projection | 69.04% | 67.48% |
| Fine-side interface density projection | 29.47% | 30.37% |
| Coarse-side interface density projection | 1.49% | 2.15% |
| Coarse exterior density projection | below 0.001% in magnitude | below 0.001% in magnitude |

The improved composite solver reduces the discrepancy while its
dominant spatial contribution remains inside the fine patch. Most of
the discrepancy in the interface force comes from density away from
the interface band. A Poisson reconstruction localizes the sources
of the acceleration difference. It does not identify when or how the
wave evolution created those density differences. See the registered
uniform resolution test in fdm_uniform_projection_1766280 for the
much smaller change under uniform refinement.
