# The missing energy increment is recovered on the eight-rank zoom

Grammar 1791696 read the step 10 HDF5 file from the
[earlier zoom](../peak_qpp_restart_1791636/). It used the repaired
18-field [binary](../peak_energy_build_1791684/) with the original
restart deck. Both comparisons start from exactly the same file.
One new snapshot of 16,803,990,752 bytes was saved. No backup was made.

At step 11 the continuous path had accumulated −1.6619221375756505e-12
since the midpoint. The old restart had added zero. The new restart
added −1.6619221375738314e-12. The remaining absolute discrepancy is
1.095e-12 of the continuous increment. Both increments agree with
the trapezoid evaluated using their individual potential samples.
The check rejected synthetic missing and double increments. The two
new history entries describe the accounting at step 10, since output
precedes the next force and energy update.

Both paths match in time, expansion factor, mass reference and initial
energy reference. The old potential differs slightly. A diagnostic
integral alone cannot establish whether particle or gas states changed.
The checkpoint already descends from a previous restart at step 9.
This change cannot recover any earlier interval lost before saving it.
