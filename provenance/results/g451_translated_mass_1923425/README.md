# Group 451 gas mass at redshift 39

The [previous comparison](../g451_translated_mass_1923404/) found
opposite changes in the gas mass even after a translation by the
displacement of each tracer centroid. At the next common epoch,
measure the same 2,015 cells and the inner 175 using the original
centroids at redshift 99. Check the fixed coordinate result first,
then compare the two common translations and the separate ones.
The hydro solver changed between the outputs. A difference between
epochs alone cannot separate numerical evolution from physical growth.

[Grammar job 1923425](queue.psv) depends on success of the
[paired measurement](../g451_present_1923299/) in 1923299.
The job reads the LLF outputs from ΛCDM 1913267 and QUMOND 1910324.
It writes no snapshots or backups. The submitted script matches
[revision d46e4348a](../../tools/g451_translated_mass.sbatch).
Submission used the following arguments in the tools directory.

```bash
sbatch --parsable --job-name=rar-g451-translate39 --dependency=afterok:1923299 --kill-on-invalid-dep=yes g451_translated_mass.sbatch d46e4348a25e2a87518ed7e7507a6da70b470ad6 z39
```

No measurement was available at registration. Before quoting a value,
check Slurm, the verified completion marker for z39, and the four
manifests in `/gpfs/kjhan/RAR_QUMOND/analysis/g451_translated_mass_1923425`.
The [independent sums](../g451_translated_mass_1923404/verify.py) apply
to either output with the two CSV files and result.json in the same
directory as the script.
