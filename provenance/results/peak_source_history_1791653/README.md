# A missing interval in the ΛCDM energy diagnostic

Grammar 1791653 read the three HDF5 headers from the
[second restart](../peak_qpp_restart_1791636/). The two paths reach
the same time, scale factor and coarse step. The restarted path still
has the midpoint values of aexp_old, epot_tot_old and epot_tot_int.
The continuous path advances all three. In code units the restarted
minus continuous difference in epot_tot_int is +1.6619221375756505e-12.
This equals the entire missing increment in magnitude.

The HDF5 reader in patch/lagRamses/restore_hdf5.f90 sets
nstep_coarse_old to the current step. In patch/cuRamses/update_time.f90
the energy update requires those counters to differ. At the first
update the integral therefore skips the interval. This diagnostic
cannot support a claim of energy conservation across restarts.
See the [field and particle comparison](../peak_l_restart_compare_1791639/)
for a separate measurement of the dynamical effect of restarting.
