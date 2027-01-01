# Can a halo in the original G451 zoom contain a million fine CDM particles at redshift 39?

Grammar job 1924011 reads [the two existing outputs](snapshots.txt)
validated by the [paired analysis](../g451_pair_update_1923299/).
The [batch script](job.sbatch) requests one CPU and 6 GiB for up to
20 minutes. The job creates no new snapshots or backups. The
[preflight](preflight.json) and [submission](submission.txt) identify
the partition choices, code and parent jobs.

At [redshift 48.98](../g451_overdensity_1911018/) an upper bound of
167,250 excluded the target in every sphere with a mean density of
200 times the critical density. The same [calculation](../../tools/g451_resolution.py)
at redshift 39 counts only the lightest CDM particles. For each radius
interval, an enclosing block must contain enough total mass to reach
the target density at the smallest radius. The particle count in the
block bounds the count in the sphere from above. A bound above one
million would require a separate halo measurement.

Only the ΛCDM calculation contains CDM. The additional aperture
measurements use each model's gas density peak inside the original
2,015 cells. They are independent of the upper bound across all
centres. Neither peak defines a stellar disc. The job writes to
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_resolution_1924011`.
The registration contains no measurement at redshift 39.
