# Continuing G451 from redshift 39 to 29

Grammar job 1892570 passed eight [offline tests](../../tools/test_g451_next.py)
at revision f19744198dd88a4d34da43ad6fed202bb8963c97. The tests used
example counters, the two archived namelists, the existing executables,
and a simulated submission function. The IDs 100 through 103 in
[tests.log](tests.log) are examples. The test job launched no simulation.
Verify the compact files with `sha256sum --strict -c artifacts.sha256`.

Grammar accepted the [conditional submission](../../tools/g451_next.sbatch)
as **1892584**. At 02:47 KST on 30 December 2026 it was pending on all
three dependencies. Slurm's stored script matched [job.sbatch](job.sbatch).
The successful completion of job 1892584 would establish submission of
the two restarts and analysis only. Each integration has separate
checks of the solver, output, and restart.

| Prerequisite | Job | Required evidence |
| --- | ---: | --- |
| Cost, storage and output schedules | 1890337 | Candidate inputs for both models after 1804893 and 1804895 |
| Memory and wall time | 1891436 | Updated MPI accounting and predictions after 1890337 |
| Paired kinematics | 1890199 | Measurements using both output 00005 files |
| Paired mass history | 1804899 | Matching inventories from the same two parents |

## What will run

The [decision code](../../tools/g451_next.py) rereads the measured
inventories, compares the prepared namelists against the archived
physics settings, and checks the forecasts from both estimators.
The redshift 39 outputs must have no stellar births or sinks. The
direct interval must fit 512 updates and the 46 hour allocation
under the stress estimate. A failed check leaves the decision for
review. No automatic intermediate dump at redshift 34 is enabled.

Each restart reads 00005. Each requests a single output 00006 at
$a=1/30$ with matching enabled. Both set noutput to 1, tout to
$10^{100}$, and foutput and fbackup to one billion steps. The latest
available outputs at submission occupy 17,016,522,480 bytes for
ΛCDM and 10,865,654,568 bytes for QUMOND at different epochs.
The filesystem had 39,423,102,156,800 bytes available. The job
replaces the provisional estimate with the measured redshift 39
sizes and requires twice the sum plus 8 GiB free.

ΛCDM uses eight ranks with 32 GiB per rank or 16 GiB when the
[measured memory rule](../g451_resources_1891397/README.md) permits.
QUMOND uses 16 ranks with 20 GiB each and the [tested remapping of
potential guesses](../g451_remap_check_1860975/README.md). The private
experiment with different Hilbert boundaries remains separate.

The two restarts depend on the success of job 1892584. The paired
analysis also depends on both restarts succeeding. The submission
checks for previous runs and queued duplicates and records a single
claim in `/gpfs/kjhan/RAR_QUMOND/analysis/g451_direct_1804893_1804895`.
If submission stops partway, inspect the claim and Slurm records
before any retry. The actual job IDs and absolute run namelist paths
will appear in the claim's children.jsonl and in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_next_1892584`. The latter
directory will also contain plan.json and the two preflight namelists.
