# QUMOND cooling inventories for the G451 production build

The first G451 L13 step from Grammar job 1914869 logged two
whole-box inventories per cooling level. The 13-level sweep had
26 calls. At each of the 12 transitions between levels, the
inventory after cooling at one level exactly matched the
inventory before cooling at the next level. We now report the
same aggregates using one full scan before the sweep and one
after each level. The L13 sweep requires 14 full scans and global
reductions. The gas integration and gravity solve use the same
code paths.

Grammar job 1915874 compared the original QUMOND executable used
in the G451 L13 trial with a version that relinked the two
affected objects. Both MPI steps finished eight updates on four
ranks from the same verified seed-test inputs. The batch stopped
when its analysis could not import a parser dependency. Grammar
job 1915893 checked the saved states and complete logs from those
two steps using the corrected parser setup.

The 128 cooling records agreed exactly. All attributes and all
250 numerical datasets in the two HDF5 outputs also agreed,
including the state of 65 stars and two black holes at
$a\simeq0.020254$. The eight-level test saved 56 whole-box scans
and reductions over eight steps. The [result](result.json) gives
the measured coarse-step times, which were 7.34 and 7.29 seconds
in total. The actual wall-time gain in an L13 integration awaits
a measurement at that resolution.

The validation kept the inputs, revised binary hashes, measured
values and logs. The [cleanup record](cleanup.txt) identifies
the two small test outputs removed after successful comparison.
