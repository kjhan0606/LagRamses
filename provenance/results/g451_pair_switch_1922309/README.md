# Restoring the redshift 39 comparison for G451

The recovered QUMOND calculation 1910324 recorded its parent manifest
digests in `parents.sha256`. Its input and artifact lists both seal that
file. The original analysis 1914530 looked for the two digests directly
in `inputs.sha256`. The check would have stopped before the paired
measurement and registration of the next Lambda CDM interval.

The [replacement](jobs.jsonl) uses [cc8593307](https://github.com/kjhan0606/LagRamses/commit/cc85933071a494c51e5e5c24b0f0952e4f98c754).
It checks both lists, verifies all five entries in the QUMOND parent
manifest and checks that the HDF5 link resolves to the selected
step 621 checkpoint. The Lambda CDM input directly lists its two parent
digests. We exercised the check on the actual QUMOND files and on the
live Lambda CDM input list with a provisional digest in a temporary
directory. Production still requires the complete outputs and their
own manifests.

| Previous job | Replacement | Purpose |
| --- | --- | --- |
| 1914530 and 1921517 | 1922309 | Measure mass, kinematics and proper rotation at redshift 39, then register the next interval |
| 1921774 | 1922310 | Compare the gas at different elapsed times |
| 1921518 | 1922311 | Register the redshift 29 rotation comparison |
| 1922198 | 1922312 | Measure circulation |
| 1919604 | 1922313 | Measure shear |
| 1919605 | 1922314 | Plot shear |

The [preflight](preflight.json) covered all six scripts. We checked the
stored scripts and [submission arguments](new.psv), then verified the
[new dependencies](switch.psv) before cancelling the seven superseded
jobs. No job in this switch writes a simulation snapshot. The controller
can submit a subsequent integration after the current writers pass.

The [QUMOND submission](registration.json) for redshift 29 matched the
archived input digest. The controller waits for an active writer. Once a
writer has finished successfully and the controller verifies its output,
it checks the checkpoint manifest again at dispatch. It passes both writer
IDs to the measurement but omits the finished writer from the new Slurm
dependency. [Slurm limits the time for registering afterok dependencies](https://slurm.schedmd.com/sbatch.html#OPT_dependency).
Grammar reported a MinJobAge of 300 seconds.

The [parent and rotation tests](unit.txt) and [registration tests](registration-tests.txt)
include incorrect parent paths, changed digests, missing dependencies and
conflicting receipts. The synthetic controller replay also reached the
redshift 4 decision with a mock scheduler. None of these software checks
demonstrates galaxy formation or successful evolution to redshift 39.

[Slurm accounting](checked.psv) confirms that all seven cancellations
had zero elapsed seconds. The [queue after replacement](after.psv)
shows 1922309 waiting on the running Lambda CDM writer 1913267.
The existing QUMOND writer 1913546 was still waiting for priority.
The [live clock estimate](live.json) uses the last twelve completed
Lambda CDM updates. At the measured rate, the solver would reach
redshift 39 at about 07:22 KST on 2 January 2027, before writing
and validating the output. The new jobs have yet to read this output.
