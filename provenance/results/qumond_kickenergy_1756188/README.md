# Location of the negative gas internal energy in the L8 trial

Grammar 1756188 used a99352a and the retained [failed run](../qumond_liveeight_1756061/failure.md).
PREFIX_ONLY marks a diagnostic of an incomplete trajectory. It includes
the failed step's phase-zero records only up to the first gravity kick.
The cell IDs and levels in each phase-zero table match all 31704 leaves
of the fixed mesh. We checked the momentum increment using source density,
acceleration and half step. Internal energy density uses the receiving
density on both sides of this kick, subtracting squared momentum density
divided by twice the receiving density from total energy density.

Through step 7 every recorded phase-zero internal energy is positive.
Step 8 has the same 43 nonpositive cells on both sides of the kick.
The minimum before the kick is -1.5055261e-6 in code units. The largest
absolute change across all recorded kicks in this phase is 4.34e-18.

All 43 affected cells lie in the third L8 layer counted from the outer
face of the refined cube. Its fine index range is [126,146) on each
axis. Layer 2 therefore lies immediately inside the original dense
cube [128,144) on the 256 mesh. The original density discontinuity and
the distance to the refinement boundary covary in this experiment.

## Interpretation

The d8827b5 build uses patch/cuRamses/godunov_fine.kjhan.f90.
Within set_uold, add_gravity_source_terms records the phase-zero
states around the explicit gravity update. With qh_publish the
subsequent synchro_hydro_fine call is skipped in
patch/lagRamses/amr_step.jaehyun.f90. The printed godunov+sync
label therefore covers a wider interval than the kick. Pressure
correction was disabled. The negative state already exists in unew
before this kick and before cooling. Earlier gravity effects, transport,
source history and boundary treatment remain possible contributors.

Grammar 1756212 uses 7e8fd5a, one CPU and 24 GiB for up to two hours.
Only slope_type changes to zero, suppressing reconstructed gradients.
The effective file is
/gpfs/kjhan/RAR_QUMOND/runs/qumond_l8_flat_from_1756061/l8/seed/effective.nml.
It retains the eight steps of 0.05 and zero scheduled dumps and backups.
This more diffusive control cannot establish production accuracy.

[Energy extrema](energy.csv) · [Cell coordinates](affected.csv)
