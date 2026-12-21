# Third paired cosmological zoom to redshift 39

The collisionless parent selection used NGC 1744 photometry for Group 470.
At z = 99 both models cover the [same 2,334 parent cells](../g470_seed_pair_1801818/)
and use the same phases. Their initial gas fields and cosmological expansion
histories differ. The two [first updates](../g470_first_1801837_1801838/) passed.
The observational anchor does not identify a simulated galaxy.

Grammar 1805182 checked both G470 executables and all physics settings
against G451. The gas, particle and mask files come from the G470 input
directories. The checks included the file digests, the restart scripts
from the [z = 39 schedule test](../g451_z39_1804886/), and the two first
step inventories. The effective.nml files in this directory are planning
examples from the first epoch. The integration script constructs the actual
decks from verified previous checkpoints. The full manifests refer to
/gpfs/kjhan/RAR_QUMOND/analysis/g470_extend_check_1805182.

| Output | QUMOND | ΛCDM | Requested epoch |
| --- | ---: | ---: | --- |
| 00002, previously queued | 1802776 | 1802777 | QUMOND step 320 |
| 00003 | 1805185 | 1805186 | QUMOND step 480 |
| 00004 | 1805187 | 1805188 | QUMOND step 621 |
| 00005 | 1805207 | 1805208 | Both at a = 0.025 |

All six new jobs use revision 1ec794fa5. At outputs 3 and 4 the QUMOND
deck uses aout = 1.1 and foutput = 480 and 621, respectively. ΛCDM takes
aout from the actual QUMOND output. If the QUMOND time step reaches its
cap throughout, the two scale factors are approximately 0.01671334 and
0.02000708. The final decks use match_aout at z = 39. In the four
scale-factor runs foutput = 10^9. All six use noutput = 1, tout = 1e100
and fbackup = 10^9, for one checkpoint each and no backups.

Each job has 46 hours. QUMOND uses 16 CPU ranks and 320 GiB. ΛCDM uses
eight ranks and 256 GiB. The first-step estimates are 11.0 and 17.5 GiB
per dump, respectively, about 85.4 GiB for these six. There were 62.43 TB
free before submission. The launcher checks the space again against the
previous file size. Actual inputs and policy.json will be under
/gpfs/kjhan/RAR_QUMOND/runs/g470_{extend,step621,z39}_{q,l}_JOB/effective.nml
and its containing directory.

Slurm rejected a double dependency for the first attempted z = 39 job.
Each accepted z = 39 job requires 1805188 to succeed. That job in turn
requires 1805187. The two earlier submissions remained intact.
Grammar 1805209 will compare the masses and elapsed proper times in both
models at outputs 4 and 5. Grammar 1805210 will measure the stellar
associations after the mass checks. All controller scripts matched the
pinned sources. No evolved output from this chain was available at submission.
