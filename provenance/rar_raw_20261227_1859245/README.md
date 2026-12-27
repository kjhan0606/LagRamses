# RAR test snapshots removed on 27 December 2026

The operator requested removal of unneeded raw simulation data. We
removed 119 HDF5 snapshots from 52 test directories under
`/gpfs/kjhan/RAR_QUMOND/runs` at 09:01 KST. The files occupied
412,443,181,056 allocated bytes (384.12 GiB). GPFS is shared and the
change in free space across the filesystem can differ from this amount.

| Completed tests | Files | GiB allocated |
| --- | ---: | ---: |
| QUMOND mesh boundaries, time integration and Newtonian controls | 40 | 138.22 |
| Dark matter mesh and reader tests | 11 | 26.44 |
| Dark matter restarts and output schedules | 28 | 76.78 |
| Early uniform growth pilots and controls | 12 | 53.57 |
| Prescribed sources and force convergence | 25 | 42.14 |
| Hydrodynamic restart comparisons at step 11 | 3 | 46.96 |

The [manifest](manifest.tsv) gives paths relative to the RAR calculation
root, sizes, prior snapshot hashes where available and the checksums of
the surviving results and headers. The [removal log](removed.tsv) lists
the files actually unlinked. Copies of both tables are in
`/gpfs/kjhan/RAR_QUMOND/audits/rar_raw_20261227_1859245`.
The run directories still contain the original completion records,
inputs, logs and checksum lists. A historical completion marker alone
does not establish availability of a raw snapshot. Reprocessing a
removed field requires a surviving duplicate or regeneration.

Grammar inventory job 1859245 completed enumeration but exited with
status 1 when the checksum command looked in the wrong directory.
We moved the three completed tables from the calculation root to
`/home/kjhan/BackUP/rar/provenance/rar_raw_20261227/index_1859245`
and verified their checksums across the move. Selection used named
tests, a completed run, a measured result and a matching snapshot
header. We excluded linked targets, initial conditions, catalogues,
observations, FDM runs and the G451 sequence. The step 10 restart
input for the hydrodynamic comparison remains available.

The [post-removal checks](verified.json) accounted for all 1,213
regular RAMSES HDF5 snapshot files in the inventory. Each of the
1,094 surviving files had the original inode, size and modification
time. We verified the hashes of 49 distinct result files and all 119
associated info files. We checked the six G451 snapshot sizes against
the run summaries, the restart links, input paths and run manifests.
The inventory check did not recompute the full HDF5 data hashes.

## Copies of the same dark matter checkpoint

The input history identified three further copies of the same redshift
four checkpoint. The test scripts copied the original from the
continuous run, compared each copy with the source and recorded a
common hash. Grammar job 1860467 [verified](z4_copies_1860467/storage.sha256)
the four current data files and four headers. Each HDF5 file had
the same SHA-256 digest and occupied 3,096,903,680 allocated bytes.
The owner, size, inode and timestamps of each file matched the audit
at the time of replacement.

We kept the original in
<code>runs/dmo_rz4_1269416/continuous/output_00001/data_00001.h5</code>
and replaced only the [three duplicate inputs](z4_copies_1860467/linked.tsv)
with relative symbolic links. The historical paths resolve to the
original inode. Any future test requiring a writable input must make
a private copy before editing the data. The other output files and
all headers are unchanged.

The [final path check](z4_copies_1860467/postcheck.json) accounts for
1,213 original files. The 119 deleted snapshots and three duplicate
inputs released 421,733,892,096 bytes of raw allocation (392.77 GiB).
The new links occupy 3,072 bytes. The other 1,091 regular files still
have the original inode, size and modification time. The six G451
production files also passed [full checkpoint verification](../results/g451_region_history_1860287/).
No simulation or initial conditions were regenerated. The on-disk
copy of the verification is in
<code>/gpfs/kjhan/RAR_QUMOND/audits/rar_raw_z4check_1860467</code>.
