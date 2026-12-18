# Sensitivity to the cooling setting used in the L14 pilots

Grammar 1776352 ran the fixed gas problem with cooling_varmax 4. The L14 [LCDM](../peak_pilot_l14_1775743_l_match_1776256/effective.nml) and [QUMOND](../peak_pilot_l14_1775743_q/effective.nml) pilot namelists both use this value. We reused the 4096 comparison from [1776343](../g434_flux_tol_1776343/). The script checked the initial fields, all 32 integrated cooling durations and the runtime parameter. The namelists of each gas pair differ only in cooling_varmax.

For each field X the table gives the volume-weighted norm of X(4) minus X(4096), divided by the norm of X(4096). In the last column X denotes the signed QUMOND minus Newtonian field. All entries are fractions.

| Field | Newtonian gas | QUMOND gas | Difference field |
|---|---:|---:|---:|
| Density | 2.314e-9 | 2.314e-9 | 1.746e-6 |
| Peculiar velocity | 2.166e-8 | 2.168e-8 | 2.772e-8 |
| Acceleration | 2.095e-8 | 2.084e-8 | 2.073e-8 |
| Internal energy density | 0.01047 | 0.01047 | 0.01552 |
| Specific internal energy | 0.01053 | 0.01053 | 0.03393 |

At z near 49 the thermal state responds more strongly than the acceleration in this short gas test. The initial temperature, mesh and mass content differ from the L14 zooms. The Newtonian run contains only gas. Neither the force sensitivity nor the thermal shift bounds the error in a galaxy rotation curve. Use a matched zoom segment with its own temperature and density distribution before changing production settings. The test wrote no snapshots and changed no defaults.
