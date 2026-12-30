# Gas and stellar mass in four G451 output pairs

[Grammar 1804861](job.sbatch) checked the mass histories from the
inventory and unit headers at four common redshifts. The [last
pair](../g451_pair_update_1890162/) reaches redshift 48.982 after
31.55 Myr in ΛCDM and 79.75 Myr in baryon-only QUMOND, measured from
redshift 99. Both [inventories](result.json) give zero stellar mass
and zero sinks. Tracer-weighted gas mass extends across the tagged
region. Gas mass summed over the initial 2,015 cells can change as
gas crosses their boundaries.

Run `sha256sum --strict -c artifacts.sha256` in this directory.
The files include small metadata and measurements only. The raw
checkpoints remain in their respective simulation directories.
