# Timed QUMOND FFT replay on the G451 zoom

Grammar job 1917702 will read the verified QUMOND snapshot at
redshift 39 from job [1910324](../g451_z39_validation_1910324/).
The preceding [restart check](../g451_q29_advance_1913546/)
restored its saved 64-rank domains. Replaying this state lets us
measure the cost of the shared FFT setup on the actual 48.6
million leaf cells before considering the code for later restarts.

The four three-update runs use one 64-task allocation.
They run in reference, shared FFT, shared FFT, reference order.
The comparison checks the host and CPU affinity of every rank
and compares both timings after the initial update of each run.
It also checks the expansion clock, leaf counts, gas inventories,
linear solver residuals and the force samples from the full box
and the zoom region. The [effective input](effective.nml) preserves
the prior gas physics, disables scheduled and periodic output,
and permits three updates from step 779. The job writes zero
simulation snapshots and zero backups.

The reference uses the executable that wrote the redshift-39
snapshot. The candidate recompiles two Fortran files with the
same compiler, options and link command. A local compile and
link rehearsal verified all 267 unaffected objects and module
files against the original build manifests. The [small hydro
replay](../g451_q_fft_native_1917557/) separately tested the change
on a control with stars and black holes. The 64-rank timing is
pending. The allocation requests 6 GiB per task and has a
70-minute limit.

The [preflight](preflight.txt) records the Slurm check before
the submission. The batch script stored by Slurm matched the
staged script byte for byte. The work directory is
<code>/gpfs/kjhan/RAR_QUMOND/analysis/g451_z39_fft_replay_rbsAIQC6</code>.

## Reader dependency verified on 2 January 2027

Before allocation on Grammar, an isolated import of the comparison
script failed because the cosmology reader imports
`check_grafic_zoom_reader.py`. We added that file from the verified
restart directory and compared it byte for byte with the file in
the submitted Git revision. A second import succeeded with the
library and Python search paths unset. The [supplementary hashes](reader_supplement.sha256)
cover the added reader and the original script and input manifests.
The Slurm script and all original inputs stayed unchanged. Future
submissions check both readers and import the comparison before queuing.
