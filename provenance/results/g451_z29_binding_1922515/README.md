# The two original G451 integrations to redshift 29

At 03:56 KST on 2 January 2027 the [ΛCDM calculation](status.json)
had reached step 857 at redshift 45.3004. The preceding twelve updates
took 75.28 seconds each. The [queue](latest.psv) placed QUMOND job
1913546 at 04:25. This estimate can change. No ΛCDM job to redshift
29 has been submitted by this replay.

## Which calculation sets the earliest common time?

With zero delay after ΛCDM reaches redshift 39, its [projected finish](outlook.json)
at redshift 29 is around 14:03 KST. QUMOND would reach the same
epoch around 11:36 if allocated at 04:25. A QUMOND start before
about 06:53 would still put ΛCDM last at these rates. An hour of
additional ΛCDM delay pushes the common time to 15:03. Delay includes
writing and checking the ΛCDM checkpoint, the paired analysis at
redshift 39 and the queue for the next integration. The estimates
exclude validation at redshift 29. The four-step estimate changes
the common time by less than one minute. Future refinement can
change both the update rate and the number of updates.

The [calculation](outlook.sh) uses the [earlier method](../g451_z29_outlook_1913267/),
the new controller ID and a longer prefix of the same log. QUMOND
timings come from job 1910324. Its redshift 29 continuation was
still pending at the time of the check.

## Check of the submitted jobs

We compared the [scripts held by Slurm](slurm.sha256) with their
Git revisions and replayed the [submission lines](argv.psv) from
03:52:55. The [check](replay.py) verified the manifests of the
previous paired measurement and restart probe 1913486. Changing only
the restart number, step limit and requested scale factor in the
verified QUMOND deck reproduced the planned input digest exactly.
The probe points to the same redshift 39 file. We checked this link
and the manifests without rehashing that large HDF5 file.

The [four simulated decisions](replay.json) reuse QUMOND 1913546
and request only a new ΛCDM integration. While QUMOND is pending,
running or completing, the paired measurement depends on both writers.
The completed case assumes that the controller has already checked
the QUMOND output. A synthetic receipt exercised the subsequent
dependency choice. The ΛCDM deck digest and child IDs are placeholders.
The rotation observer selected the paired measurement in all four
cases. Altering the submitted QUMOND deck digest triggered rejection.
These checks cannot certify the future snapshot or the Slurm allocation.

Run from this directory on Grammar with the original manifests available.

```bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c bundle.sha256
/home/kjhan/miniconda3/bin/python -IsB replay.py | cmp - replay.json
bash outlook.sh | cmp - outlook.json
```
