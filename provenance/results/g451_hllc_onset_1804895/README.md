# When did the original G451 ΛCDM calculation first report negative internal energy?

The first warning occurred within **nine updates** after the restart
at redshift 48.9821. At least **240 of 248 updates** to redshift 39
produced a warning. The run used the HLLC flux. We exclude the output
from the model comparison even though all 52,521,400 gas leaves in
the saved snapshot have positive internal energy.

## Evidence

The [log audit](audit.json) covers eight MPI ranks in each of two
successive level-12 runs. Both runs used the same executable. Job 1804836
recorded no warning after the hydrodynamic update and synchronization
over 200 updates labelled 572 through 771. Job 1804895 read the resulting
checkpoint at step 772. Its last update has label 1019. The next line
after the step 1020 header reports completion. The paired inventory and
clock records therefore cover 248 updates.

The executable reports source revision
[057190887](https://github.com/kjhan0606/LagRamses/tree/057190887c8c7136747de8c7921b309fee187268).
The [outer loop](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/cuRamses/adaptive_loop.jaehyun.f90#L188-L189)
calls the base level once per coarse update. The [level recursion](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/amr_step.jaehyun.f90#L995-L1002)
visits finer levels. At the [check after synchronization](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/amr_step.jaehyun.f90#L1133),
each rank [prints one line](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/cuRamses/diag_eint.f90#L110-L118)
if any local leaf at the requested level has negative internal energy.
All warnings occur on the base grid at level 8.

The file `rank_2.log` contains 240 reports. Each must refer to a
different update. Even if all eight updates without a report on
this rank came first, the earliest report would have label 780.
The earliest possible label is 772. The corresponding redshifts
after the updates are 48.58 and 48.94, respectively. The logs give
no exact step for the first report across ranks. The first warning in
`rank_0.log` only appears at label 999.

The [earlier check](../g451_z39_q_diagnosis_1913386/) counted 1,178
reports and 6,922 cell visits across all ranks. Different ranks can
report during the same update, and a cell can appear more than once.
The logs do not locate the affected cells relative to the traced gas.
The observation applies to the original run alone. It motivates checking
all ranks throughout the [LLF repeat](../g451_llf32_restart_1913181/)
from the shared checkpoint. A clean early interval alone cannot qualify
the redshift 39 state.

## Replay

From this directory, run `python3 audit.py /gpfs/kjhan/RAR_QUMOND/runs`
and compare stdout with `audit.json`. The audit reads the archived text
records and checks the link to the parent snapshot. It does not read
the gas arrays or rerun the simulation.
