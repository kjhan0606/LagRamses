# G451 restart test at redshift 58.832

The [ownership replay](../g451_hilbert_1892062/README.md) suggested
that a histogram with 65,536 bins would reduce the peak rank load.
Grammar job 1892149 built a private executable and passed the fixed
epoch regressions with and without FFT preconditioning. It completed in
13 seconds. The two [compilation units](../../tools/g451_balance_sources.py)
are generated in the private directory. The executable requires the
step-480 configuration, 16 ranks and an explicit choice of partition.

The [paired job](../../tools/g451_balance.sbatch) was submitted as
1892173 on 2026-12-30 at 02:18 KST, with reduced priority. Slurm's copy
matched the staged script. The [policy](paired_policy.txt) lists both
effective namelists. They are identical. Each arm uses the same executable,
the same step-480 checkpoint and the same remapped potential guesses.
No dumps or backups are scheduled. The balanced arm runs first to expose
any failure in redistribution before spending time on the reference.

Each rank must receive exactly the predicted count at every level.
The [comparison](../../tools/g451_balance.py) requires matching positions
at each publication, including repeated times across mesh changes. It
checks gas mass, energy, tracer mass, acceleration and density. Sampling
covers the box and the subset in the 2,015 parent cells. This subset
uses fixed comoving positions. It cannot identify the descendants of
individual gas elements.

The build tests do not establish equivalence after redistribution.
Inspect the paired job's final status, both restart comparisons and
comparison.json before interpreting elapsed times. One pair can screen
for a large change in cost. It cannot establish a production speedup or
validate runs with stars, sinks or a different resolution.

The build manifests refer to files in
`/gpfs/kjhan/RAR_QUMOND/builds/g451_balance_build_1892149`.
The staged manifests refer to
`/gpfs/kjhan/RAR_QUMOND/runs/g451_balance_hcU00Tu1`.
The two executables remain on GPFS.
