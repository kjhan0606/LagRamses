# The G451 pair from redshift 39 to 29

Both original runs now target the same expansion factor, 1/30. The
[controller](../g451_pair_update_1923299/forward/children.jsonl) assigned
ΛCDM to 1923828 and kept QUMOND on 1913546. The earlier ΛCDM job
1913267 ends at redshift 39. Using its completion time as the arrival
time of the new ΛCDM snapshot would give a false joint forecast.

At 07:55:45 KST on 2 January 2027, the [sample](sample.json) places
QUMOND at redshift 32.648. Its most recent 4 and 12 updates took
124.21 and 129.41 seconds per update. Both estimates give 69 more
updates. At unchanged speed the solver reaches redshift 29 between
10:16 and 10:25 KST, before writing and checking the snapshot.
Changes in refinement, throughput or step size can move this interval.
The [queue](queue.txt) gives no start time for ΛCDM. No common time
can be estimated yet. Job 1923829 requires both writers to finish
successfully before it can analyse the pair.

The [monitor](../../tools/g451_z29_status.py) projects the slower
arrival separately for each window once both rates are available.
After one writer finishes, it uses the remaining writer's clock. It
withholds a window if the inferred steps or time exceed the allocation.
A successful exit, a record of the target expansion factor in a log,
and a checked snapshot are distinct states.

For a completed run the monitor checks the writer's completion markers,
input digest, metadata digests, header, epoch, step, file size and
population counts. It reports the writer's HDF5 checksum. It does
not read the hydro arrays or recalculate the HDF5 checksum. The
[redshift 39 replay](replay39.json) checked those records against
the existing ΛCDM and QUMOND snapshots from 1913267 and 1910324.
Both boxes still contained zero stars and zero black holes. The
[rotation profiles](../g451_pair_update_1923299/rotation/rotation.json)
use the tagged gas. No rotation radius can be derived from a box census.

## Read the current state

Run these commands from `provenance/tools` on the shared filesystem.
They read the Slurm records and the bounded tail of the rank logs.

```sh
export PYTHONPATH=../../tests OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ssh -o BatchMode=yes grammar.kias.re.kr \
    'sacct -XP -j 1923828,1913546 --format=JobIDRaw,JobName%42,State,ElapsedRaw,AllocCPUS,TimelimitRaw,ExitCode' |
    /home/kjhan/miniconda3/bin/python -sB g451_z29_status.py /gpfs/kjhan/RAR_QUMOND/runs /dev/stdin
/home/kjhan/miniconda3/bin/python -sB -m unittest -v test_g451_z29_status \
    test_g451_l12_restart_status test_g451_live_mesh test_g451_pair_progress
```

The [software tests](tests.txt) include incomplete logs, a stale
allocation, a changed header and a shortened output file.
