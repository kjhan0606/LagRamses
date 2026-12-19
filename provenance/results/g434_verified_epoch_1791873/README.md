# Group 434 at z = 65.5823 passed the snapshot check but failed during evolution

Grammar 1791873 checked the full SHA-256 digests of both archived
snapshots against the committed manifests. The headers agree in scale
factor to better than one part in 10¹². At QUMOND step 195 the source
generation, previous step, synchronization schema and text header agree.
The two snapshots cover the entire volume at their respective leaf levels.
The script recomputed the internal energy density as total energy density
minus momentum density squared divided by twice the mass density.

| Snapshot | Leaves | Nonpositive internal energy density |
|---|---:|---:|
| ΛCDM 1767882 | 76,321,036 | 0 |
| QUMOND 1765639 | 72,006,460 | 0 |

The combined ΛCDM log contains 78 rank reports after Godunov updates and
synchronization. All occurred at L8. The sum of the printed negative
counts is 296,684 with no counter overflow. The same cell can contribute
more than once. The first report follows the fine-step 4 line in the log.
MPI buffering limits the accuracy of that timing. The lowest reported
internal energy density was −1.619 × 10⁻¹² in ΛCDM code units. The
diagnostic scans active leaves with positive mass density. It does not
locate the affected cells relative to the Group 434 mask.

This rules out using [the earlier pair](../g434_fullphysics_pair_1767891/)
as a thermally validated comparison. Neither the impact on the mask
nor the cause of the negative states can be inferred from this log.
A new ΛCDM integration needs to pass the intermediate checks. The
QUMOND snapshot alone does not certify all intermediate stages either.

The selection test accepted a single completed segment and a second
output at the target after a warning dump. It rejected seven invalid
cases. These were fixtures. Job 1791876 depends on successful completion
of 1781297 and checks any verified continuation against its manifests.
It records an intermediate epoch or a target, or writes HOLD for a
skipped or incomplete continuation. It cannot launch a simulation.

Verify the compact archive with `sha256sum -c artifacts.sha256`.
The two original snapshot manifests refer to separate Grammar run
directories. The snapshot files and the combined log stay on Grammar.
