# G451 solver check with stars and black holes

Grammar accepted job 1921601 at 00:41:56 KST on 2 January 2027. It was
pending at submission. The [synthetic tests](synthetic_tests.txt) check the
comparison code. They provide no evidence of a speedup or force accuracy.

The [earlier trial](../g451_regrid_1860437/) saved iterations when gas
alone sourced the QUMOND field. The question here is whether the solver
still converges to the same forces after stars and black holes form.
Both runs use the [dense test box](../g451_birth_sync_1916390_1916427/)
at redshift 49 with an elevated star formation efficiency. The candidate
maps the previous potentials onto the new mesh. The test rejects use of
a gas increment across the addition of live sources. There are eight
updates on four MPI ranks. The solver and inputs of the G451 zoom runs
remain unchanged.

The [script](../../tools/g451_live_remap.sbatch) at the recorded
[revision](revision.txt) was staged by absolute path with arguments
`be229e977a5cca855ef2b2734d49a70747684987 stage`. Slurm received the
[same script](scripts.sha256) with the second argument set to
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_live_remap_6DqvyS9f`.
The [input hashes](inputs.sha256) cover both identical copies of the
[namelist](effective.nml). The [scheduler check](preflight.json)
estimates a start time. The [accounting entry](accounting.psv) has
no actual start time.

The [comparison](../../tools/g451_live_remap.py) checks 20 field solves
and three mesh changes. Each comparison requires matching leaf geometry,
source identities and event counts. It reports cell acceleration errors
weighted by volume and particle errors with equal weights. Particle
velocities precede the final kick. The review thresholds govern storage
only. We keep all 408 temporary tables if the comparison fails or flags
a discrepancy. A successful check leaves the measurements, logs and
digests in the run directory and removes only the listed tables. Neither
run requests a snapshot or a backup during the test.
