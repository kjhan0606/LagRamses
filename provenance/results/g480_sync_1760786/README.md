# Group 480 L11 synchronized velocities

[Build 1760778](../g480_build_1760778/README.md) preserves both the pre-kick velocity and the realized post-kick velocity. Grammar 1760786 at 0117ac68 compares the 13 original ten-channel samples with the [reference](../g480_series_1759522/README.md) and checks each update using the sum of individual half kicks. The [verification table](sync.csv) scales the largest absolute component discrepancy by the maximum component magnitude among the before, after and kick arrays. This checks the additive update averaged over eight particles in each of 187,520 L10 blocks. It cannot validate the timestep choice independently.

## Force sampling

Grammar 1760887 at 8323c3f5 uses the actual change in post-kick velocity as the reference. The [calculation](../../tools/g480_cadence.py) integrates accelerations between selected samples with trapezoidal weights using printed code times. For the vector comparison subtract the mean of each region. The shear uses the symmetric trace-free gradients on the [initial octets](../g480_octets_1760612/README.md). The two regions overlap. The simulation time steps are unchanged. Only the stored samples used to estimate each integral are varied.

[Errors](cadence/cadence.csv) are relative norms. The interval statistic stacks the velocity changes over disjoint time intervals. The cumulative statistic compares the integral across the entire window to the final minus initial velocity. Gain projects this integral onto the measured change. The residual after fitting this coefficient tests whether a single amplitude correction suffices.

Grammar 1760786 completed in 16 min 49 s. All 13 records passed with maximum scaled discrepancy 5.264 × 10⁻¹⁶. The initial synchronization kick is zero. All 12 subsequent kicks are nonzero. The final expansion factor is 0.02704831. No snapshots or backups were produced.

Relative errors across the first 12 coarse intervals

| Selection | Statistic | Interval, all samples | Cumulative, all 13 | Cumulative, every other sample | Cumulative, endpoints only |
|---|---|---:|---:|---:|---:|
| Virial intersection | Velocity | 0.241% | 0.113% | 0.196% | 4.064% |
| Inner union | Velocity | 0.257% | 0.077% | 0.196% | 4.341% |
| Virial intersection | Local shear | 2.070% | 0.665% | 1.183% | 7.774% |
| Inner union | Local shear | 1.932% | 0.244% | 1.069% | 9.227% |

Local errors partially cancel in a cumulative comparison. At the densest cadence fitting the gain still leaves 0.664% and 0.237% cumulative shear residuals. Preserve intermediate samples. The error in a difference of two simulations depends on the covariance of their errors, so these single-run numbers do not calibrate the L11 versus L12 comparison.

The full binary series and run log remain under /gpfs/kjhan/RAR_QUMOND/runs/g480_sync_1760786. Verify retained files with `sha256sum -c --ignore-missing inputs.sha256 artifacts.sha256 velocity.sha256` and the cadence directory with `sha256sum -c artifacts.sha256`.
