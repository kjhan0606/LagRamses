# Calibrated baryon-only QUMOND zoom at the first checkpoint

**Recovery on December 19.** See the [updated job dependencies](../../peak_segment_recovery_2026-12-19.md). The original schedule below predates the node failure.

Grammar 1782177 completed all nine intervals in 54 min 33 s on 16 ranks.
It wrote one 10,653,558,992-byte HDF5 snapshot at step 8, a =
0.01007596192292711. The subsequent step provides a reference for the
restart comparison. The full manifest passed a second check against the
snapshot and rank logs on GPFS. This directory contains the compact
evidence and both manifests. The raw files stay under
/gpfs/kjhan/RAR_QUMOND/runs/peak_dual_series_1782177.

The dump audit counted 47,607,589 leaf cells. The minimum gas density
in code units was 0.997393 and the minimum specific thermal energy was
1.66594e−12. The maximum recorded gravity solver residual was 9.96e−10.
The first and ninth endpoint gas masses differ by about 2.33e−12 in
code units. There were no stars or sinks in the snapshot. The enabled
feedback modules have yet to be tested on a formed galaxy. The legacy
energy diagnostic has [separate limitations](../../qumond_cosmo_energy_diagnostic_2026-12-19.md).
A snapshot checksum alone cannot demonstrate reproducibility after restart.

## Continuation

Job 1782433 failed before the MPI physics comparison because its fixed
per-rank grid capacity was too small. Replacement 1782719 checks MPI
behavior with the reference per-rank capacity. Jobs 1782448 and 1782719
must succeed before replacement segment 1782728 advances to step 160.
After validation 1782728 publishes its result at the unused former 1782466
path for pinned consumers, with its actual job ID in `origin.txt`.
The subsequent Grammar job 1782680 depends on successful completion of
1782728 and uses revision 91845fdc. Its staged
/gpfs/kjhan/RAR_QUMOND/runs/peak_q320_1782680/effective.nml had SHA-256
7fb66d9478e6a29ddb374ab032caf52ef184a7ce95bd48ec7e2e8a82fb93c7ea.
The runner compares it to the preceding deck with only nrestart=2,
nstepmax=321 and foutput=320 changed. It checks the parent hashes before
launch and compares the overlap step against the preceding run after
evolution. It requires positive thermal energy at the checkpoint and no
births in this early test. Any failed check requires investigation.

With noutput=1, aout=1.1, tout=1e100 and fbackup=1000000000, the step-320
dump is the only scheduled new file set (10–16 GiB, 163 TiB free when
staged). The uniform reference reached a = 0.0138731 at that step.
The zoom clock may differ if the adaptive timestep drops below its cap.
Use the actual checkpoint epoch for any matched LCDM comparison.
