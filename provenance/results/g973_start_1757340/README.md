# Group 973 passes the first ΛCDM update

Grammar 1757340 ran the [staged inputs](../g973_stage_1757330/README.md)
with runner 014a6c63 in 8 min 29 s on eight MPI ranks. Slurm recorded
a maximum task RSS of 5,493,436 KiB for step 0. No snapshots, HDF5 dumps
or backup directories appeared.

The initial mesh accounted for all 33,649,596 particles, including
15,956,136 at level 12. No density floor added gas. T/μ started at
132.699 K. The base FFTW solve and fine multigrid checks passed.
At the synchronized boundary z = 89.24974 after 2.8630 Myr of proper
time, the gas and CDM fractions in box units were 0.15651333072
and 0.84348666929. The initial mesh bounds for gas were
[0.15640609, 0.15662223]. There were no stellar births and no L13 grids.

The heating and cooling calls accumulated 151,028,716 leaf updates
with zero nonfinite updates. Repeated subcycles contribute to this
count. For the synchronized energy check, the change minus the
accepted source was −4.55 × 10^46 erg, within the rounding allowance
of 5.04 × 10^52 erg. This check uses only the covered time interval
of the synchronized inventory.

This measures initialization and a single coarse update across the
box. Final halo membership, contamination, low-redshift force
resolution and multi-step stability remain unmeasured. The test
does not address the later [Group 434 event](../g434_negative12_1755425/README.md).
No production integration was started.

[Full audit](audit.json) · [Compressed raw log](zoom/run.log.gz) ·
[Run parameters](zoom/effective.nml) · [Uncompressed hashes](raw.sha256)
