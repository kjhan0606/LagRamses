# G451 shared FFT timing on the cosmological zoom mesh

Grammar registered job 1917645 on 1 January 2027 at 12:17:55 KST.
It reads the verified G451 QUMOND step 160 from job 1801899, at
redshift 84.470978 and 48,444,026 adaptive leaf cells. A single
allocation runs the reference, the shared FFT binary, and the
reference again. Each run performs two coarse updates with 16
MPI ranks and the same restart deck. The second update excludes
restart time from the step comparison. The two reference runs
measure timing variation within the allocation.

The test compares matching force samples, gas inventories, both
Poisson residuals, and GMRES and launcher times. The shared FFT
binary had already passed a small native replay with stars and black
holes. The cosmological input has neither stars nor sinks at this
redshift. [Native replay](../g451_q_fft_native_1917557/).

The allocation requests 224 GiB and 45 minutes. The run directories
link to the same 10,839,950,448-byte checkpoint. The effective deck
schedules zero new snapshots and zero backups. The batch tests
the output counts and the checkpoint file identity after the runs.
[Batch script](../../tools/g451_fft_zoom.sbatch).

The submitted LagRamses revision is
`bae06c8614979f9a92820cdb9b823993830eaee8`. The staged inputs are
under
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_fft_zoom_input_WIes0bqk`.
The allocation publishes the comparison under
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_fft_zoom_1917645`.
As of 12:19:42 KST the timing job and both L13 simulations were
awaiting allocation. [Slurm receipt](submission.psv).
