# Gas mass resolution at both G451 peaks at redshift 29

[Grammar job 1926673](queue.txt) follows the successful completion of
1924292. The controller measures the inner apertures. This separate
[analysis](job.sbatch) extends the profiles to 20.87 proper kpc and
measures how unequal cell masses affect sampling in successive shells.
It reads the same two snapshots even if neither contains stars. The
[arguments](arguments.txt) distinguish the analysis revision from the
controller revision. The script in Slurm matched the one used for the
[redshift 39 baseline](../g451_z39_sampling_1924710/).

The job requests two CPUs and 6 GiB per CPU for up to 20 minutes,
with no snapshots or backups. The [scheduler test](preflight.txt)
omitted the dependency and does not predict the start time.
The production restart proceeds independently of this measurement.
Before comparing epochs, check the output manifests and match inner
apertures to the original controller whenever that diagnostic succeeds.
