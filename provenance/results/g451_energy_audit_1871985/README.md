# Gas motions and the RAMSES energy diagnostic in Group 451

Grammar job 1871985 finished in 126 seconds with one CPU. We verified
the six existing [snapshots](snapshots.txt) against their checkpoint
manifests. The job also read the QUMOND log through coarse step 493 in
job 1804835. The [log measurements](ledger.json) give the byte length
and SHA-256 of each prefix through the last included step. Each restart
repeats the update after the preceding dump. We counted each update once.
The job made no new snapshots.

## Gas motion at a common expansion factor

We used the [same 2,015 comoving cells](../g451_region_history_1860287/)
in both zooms. The speed of the mass-weighted mean peculiar velocity
measures bulk motion in the selected region. We subtracted the mean
vector and computed the mass-weighted rms of the remaining three
components together. We inferred the rms adiabatic sound speed from
the thermal energy per unit mass with gamma = 5/3. All speeds below
are in km/s.

| Redshift | Model | Bulk speed | RMS about the mean | RMS sound speed |
| ---: | --- | ---: | ---: | ---: |
| 84.471 | ΛCDM | 31.112 | 10.981 | 1.196 |
| 84.471 | QUMOND | 1.525 | 0.095 | 1.192 |
| 71.082 | ΛCDM | 34.137 | 12.081 | 1.040 |
| 71.082 | QUMOND | 3.844 | 0.229 | 1.030 |
| 58.832 | ΛCDM | 37.679 | 13.378 | 0.892 |
| 58.832 | QUMOND | 8.258 | 0.478 | 0.868 |

At redshift 58.832 the ratio of the last two speeds was 15.0 in ΛCDM
and 0.550 in QUMOND. In the entire QUMOND box the ratio was 8.58.
The choice of volume matters because coherent motion can dominate
in one region. Each ratio compares two rms quantities. Relative motion
includes velocity gradients and supplies no direct measurement of
turbulence or rotational support. The [ring measurements](../g451_centre_rings_1860326/)
test for rotation. The simulations also differ in their initial
perturbations and expansion histories.

The [field integrals](paired.json) include the full box, the selected
region and the 175 cells common to the five parent selections.
We integrated over leaf cells only, checked the volumes and gas masses,
and verified positive thermal energy in every leaf. The units come
from each snapshot's companion header.

## Interpreting econs before star formation

The [generic clock routine](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/cuRamses/update_time.f90#L253-L289)
prints zero potential energy in these QUMOND runs. The stored previous
potential and its expansion integral were both zero at each of the three
checkpoints. The QUMOND solver separately reported nonzero accelerations.
The gas energy E in the generic diagnostic includes peculiar kinetic
and thermal energy. With the recorded potential terms zero, the
diagnostic reduces to (E − E1)/(E + E1), where E1 is the gas energy
after the first update in code units.

| Step | Redshift | Printed econs | Reconstructed value |
| ---: | ---: | ---: | ---: |
| 160 | 84.471 | 0.290 | 0.290012 |
| 320 | 71.082 | 0.778 | 0.777565 |
| 480 | 58.832 | 0.959 | 0.958778 |
| 493 | 57.887 | 0.964 | 0.964309 |

Over 493 updates the largest absolute difference was below 0.0005,
consistent with the displayed precision. The largest fractional gas
mass change relative to the first checkpoint was below 1.71e-13.
The largest reported field residual was below 1e-9, and the fractional
phantom mass imbalance stayed below 2.03e-14. The independent gas
energy integrals agree with the corresponding log records at the
three saved epochs to within 1e-10 in relative terms.

We also summed the change across the 13 cooling calls in each update.
The sum accounts for the gas energy change between the inventories
immediately before stellar return and after star formation to within
1e-15 of the final gas energy. No stars or sinks contributed during
these updates. The comparison covers only the specified source terms.
A global energy test would also require the work done by gravity
and the cosmological expansion terms. The value 0.964 alone cannot
measure the error in the total energy.
