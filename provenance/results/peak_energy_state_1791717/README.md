# The accounting change leaves the measured fields unchanged

Grammar 1791717 read the two step 11 outputs of the original
[restart](../peak_qpp_restart_1791636/) and the [repaired restart](../peak_qpp_restart_1791696/).
Both calculations restarted from the same step 10 HDF5 snapshot.
The test required different values of the potential integral and
identical clocks, mass references and initial energy.

On all 14 occupied levels the comparison matched grids by position
and checked the refinement flags. All 18 gas variables, the potential
and each component of acceleration agreed exactly in numerical value.
After sorting all 49,970,817 CDM particles by unique ID, no difference
was found in mass, level, periodic position or velocity. The summary
records the counts and maxima by level and variable.

This comparison isolates the code change over one coarse interval.
The [earlier comparison](../peak_l_restart_compare_1791639/) tested
the effect of adding a restart, using the continuous endpoint as
the reference. The small dynamical differences it measured still
apply. This test does not establish long-term energy conservation.
