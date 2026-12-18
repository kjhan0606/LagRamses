# Sensitivity to cooling substeps

Grammar 1776315 repeated the 8, 16 and 32 step pairs in [1776303](../g434_flux_clock_1776303/) with cooling_varmax raised from 256 to 1024. The binary, initial gas and integrated time intervals are identical. The job checked the selected setting in each log and compared the namelists. This parameter tightens the local cooling step limit. It does not specify a fixed substep count.

| Internal energy diagnostic | 256 | 1024 |
|---|---:|---:|
| Cosine of successive changes, Newtonian gas | −0.55909 | 0.99952 |
| Cosine of successive changes, QUMOND gas | −0.55911 | 0.99952 |
| Newtonian change, 8 to 16 steps | 2.191e-12 | 3.186e-12 |
| Newtonian change, 16 to 32 steps | 4.585e-13 | 1.563e-12 |
| Relative change in QUMOND minus Newtonian, 16 to 32 steps | 1.409% | 1.394% |

The direction reversal disappears in both gas calculations when we tighten the cooling step limit. At 32 steps the Newtonian field changes by 7.485e-11 in volume-weighted L2 code units between the two settings. This exceeds the shift from halving the hydro time step at either setting. The aligned changes at 1024 do not establish convergence with respect to the cooling parameter. Absolute thermal predictions require a separate tolerance study. No production defaults were changed.

The calculation uses fixed gas grids at high redshift without stars, enrichment, feedback or a CDM halo. The sensitivities apply to this test only.
