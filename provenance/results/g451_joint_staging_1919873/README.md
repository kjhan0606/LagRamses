# G451 pair analysis after the first comparison at two resolutions

The first comparison may find rotating gas without a common range of
baryonic acceleration at both resolutions. When the measured result
permits a continuation, the joint observer passes its own Git revision
to the restart planner. The planner then retrieves the next pair
analysis from that revision. The [original planner](../g451_l13_staging_1919835/)
had the corrected lookup, but the separate observer still used
45eddf933e39. A resumed analysis would have [failed](old-error.txt)
while looking for the Hilbert table below the provenance directory.

The [regression test](../../tools/test_g451_joint_staging.py) stages
the observer modules in an empty directory. It follows the actual
file lookups from the observer through the restart planner to the
pair analysis and compares the resulting table with the repository
source. The old revision reproduced the failure. The [fixed revision](revision.txt)
passed the check, the 23 staged analysis tests and the 70 tests of
the surrounding workflow. The [log](tests.txt) also includes six
pair tests run by one of the staging tests.

Grammar job 1919873 replaces the pending observer 1919848 and depends
on successful completion of 1919846. We verified the [batch script](scripts.sha256)
against the copy stored by Slurm. The restart, resolution and pair
scripts match those of the original high-resolution planner 1919835.
We checked [13 upstream jobs](registration.psv) before and after
replacement. Their commands, resources, dependencies and states were
unchanged. This registration requires one CPU, 2 GiB and at most
ten minutes. It writes no snapshots. The tests exercise file staging
and synthetic data. Galaxy measurements await the simulation outputs.
