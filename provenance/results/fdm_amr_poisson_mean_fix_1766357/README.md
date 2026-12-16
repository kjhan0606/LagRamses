# Periodic FDM Poisson mean correction

Grammar build 1766355 used lagRamses commit `40269310`. The correction
computes the mean of the complete assembled gas and FDM density on the
periodic base grid. The refined Poisson source subtracts that same mean.
The fixed composite calculation 1766357 and independent potential
analysis 1766358 completed with exit 0 and passed their checksum checks.

The control pair has the same initial interpolated fine phase, gas,
density, and fixed patch. It uses a base grid of 64 cubed with one
refined level and the archived uniform 128 cubed comparison. All
13 accepted intervals and the initial and final epochs match.
The initial reconstructed force differs from the uncorrected
calculation by 4.96e-15 in relative RMS. The two scheduled HDF5
snapshots were produced without a backup.

| Diagnostic | Before mean correction | After mean correction |
| --- | ---: | ---: |
| Inferred removed density inside fine patch | 0.15542404 | 0.99999955149 |
| Potential RMS difference from uniform after removing a constant, code units | 3.091e-6 | 4.677e-11 |
| Initial force difference on fine side of interface | 0.8878% | 0.8878% |
| Final force difference on fine side of interface | 5.0925% | 0.9296% |
| Force-change difference on fine side of interface | 5.0099% | 0.04624% |
| Force-change difference in fine interior | 4.4923% | 0.05627% |

The force errors use the final uniform RMS force in each region for
normalization. The force-change column subtracts each run's own initial
force. The baseline numbers use the phase-only control from job
1766319, postprocessed by 1766333 and 1766350. The uniform potential gives
an inferred background of 0.99999955196. The small difference from 1
comes from inferring the mean at the output epoch using the saved
potential from the preceding source evaluation and the later densities.

The revised solver logs show a mean within 2.57e-10 of one, with identical
base and fine values within each coarse step. The total wave mass change
is -1.09e-13 in code units and the maximum composite interface mass-balance
error is 4.36e-16. The result identifies the missing mean density as the
main source of the previous excess force change. The remaining final
force difference includes the initial force mismatch from unequal
sampling of the prescribed density. The correction has been tested in a
single-rank, synchronous, fixed periodic gas and wave problem. Higher
resolution, distributed, restarted and dynamic refinement runs require
separate validation.
