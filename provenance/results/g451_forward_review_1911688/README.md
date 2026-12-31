# G451 continuation through the first stellar-frame rotation comparison

Grammar job 1911704 replaced the pending restart controller 1911377.
It waits for the same two analyses of the common (z=39) snapshots
(1910331 and 1910332). The ΛCDM and QUMOND integrations that generate
those snapshots are jobs 1804895 and 1910324.

The controller prepares the matched endpoints at (z=29,24,19).
At (z=19) and (z=14), it waits for the RAR analysis of the exact
paired snapshots. If two adjacent sampled radii pass the
stellar-frame streaming checks in both models and each model has the
same sense of rotation across those radii, it records the interval
for a direct comparison. Otherwise it prepares the next paired
interval, as far as (z=9). Each continuation checks the preceding
runtime, peak memory and free storage. It schedules a single new
snapshot per model at the matched endpoint.

The sampled interval identifies a candidate for comparing two
stellar-frame curves. The local force, dynamical support and particle
resolution still require the separate science analyses.

Grammar job 1911688 verified the rank and population checks, the
simulated Slurm dependency graph and the rotation decision.
The test also rejected a RAR result from a different snapshot pair.
It used the existing restart receipts and small fixtures. It ran no
new hydrodynamic evolution.
