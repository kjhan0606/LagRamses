# G451 capture tests on Grammar

[Job 1921491](../g451_q_restart_recovery_1921491_1921495/) stopped at
the first unequal header attribute. The original failure stands.
Job 1924416 read the existing files from
`/gpfs/kjhan/RAR_QUMOND/runs/g451_q_capture_Uo6Z3rPA`. The
[diagnostic](../../tools/g451_capture_audit.py) writes no new snapshots
and leaves the original acceptance criteria in place.

## What changed at restart

Only one of 81 attributes differed at step 4. The uninterrupted branch
stored zero for ngrid_current and the restart stored 101. The reader
reported 101 immediately after loading step 2. The [HDF5 reader](../../../patch/lagRamses/restore_hdf5.f90)
sets the counter from the free list. The [writer](../../../patch/lagRamses/backup_hdf5.f90)
writes the counter separately from the per-level counts of owned octs.
Neither value describes the global number of owned octs. The two
endpoints stored 29, 34, 37 and 34 octs on the four ranks. All grid
coordinates and refinement flags agreed.

The [comparison](comparison.json) found 127 unequal datasets among 215.
The largest absolute differences divided by the peak absolute value
of each field were 3.81 × 10⁻¹⁵ for gravity, 3.39 × 10⁻¹⁰ for gas
and 5.53 × 10⁻¹⁰ for sinks. Eight of 2,113 particle rows differed in
type and ID. A row comparison alone cannot establish a physical
discrepancy. The separate [particle comparison](../../tools/g451_capture_rows.py)
matches stars by signed ID and members of the same cloud by unique
mutual nearest neighbours in the periodic box.

## Independent capture evidence

The one-rank and four-rank close pairs both left sink 2 after a capture
at step 0. The separated control and resumed branch had no capture.
In the separate [seeded restart](seeded.json), the step-4 checkpoint
contained 33 stars and two sinks. The step-5 checkpoint passed the
remnant checks and preserved all 33 stars among 41 stars in total.
Sink 1 survived. The control exercises the spatial capture criterion
with twice the nominal cell radius. No production binary or capture
policy changed.

Run `sha256sum --strict -c bundle.sha256` here to verify the archive.
The original inputs and logs are listed in the [job manifest](inputs.sha256)
and [parent checksums](parents.sha256) on Grammar.
