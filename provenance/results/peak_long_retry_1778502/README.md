# Original long-only QUMOND replay

Grammar 1778502 repeated the initial state of 1777187. The original
failed on the first nonpositive internal energy at step 620. The replay
compares recorded time, gas mass, energy and force diagnostics up to
619 steps with the previous run. It reached a = 0.020007157295234
after 621 steps with no stars or sinks.

At each of steps 620 and 621 the minmod trial gave one nonpositive
cell among 16,777,216. The runner discarded the entire level update
before exchange or gravity kicks and repeated transport with zero slopes
on the full periodic level. It restored minmod for subsequent trials.
The accepted minima were 1.608e−14 and 1.812e−14 in code units.
The largest reported imbalance was 1.311e−19. See checks.json and
flux.patch. This global change can affect short wavelengths across the
box. Only the original-sign long-only QUMOND run used it in the final
comparison.

[Grammar 1779602](../peak_parent_energy_1779602/) checked the final
snapshot separately. The minimum specific thermal energy was 0.0050124
km²/s². The rms speed was 31.6463 km/s. The gas inventory does not
establish conservation of combined gravitational and gas energy.

The snapshot and rank logs remain in /gpfs/kjhan/RAR_QUMOND/runs/peak_long_retry_1778502.
Use sha256sum --ignore-missing -c artifacts.sha256 for the local subset.
