# Cooling in the fixed AMR gas test

Grammar job 1776262 ran the isolated binary from 1776222 at z=49. The earlier attempt 1776257 lacked the Python thermal accounting module during verification. The corrected job includes its hash and reran all eight cases. Summary 0 uses the original flux accumulation and summary 1 enables net flux. Each covers Newtonian baryons and QUMOND at two steps of 0.02 and four of 0.01 in code time. Both pass the mass, gravity, clock and cooling checks.

For each time step let D be the QUMOND field minus its Newtonian counterpart at the common endpoint. We report the volume-weighted L2 norm of the change in D divided by the fine-step norm of D. Both switches give the same rounded ratios.

| Field | Relative change |
| --- | ---: |
| Density | 0.00691131 |
| Peculiar velocity | 0.00000127949 |
| Internal energy | 0.104734 |
| Acceleration | 0.00000100277 |

With net flux enabled, each internal energy field shifts by about 5.26e-12 in code units on step halving. The fine-step difference between gravity laws is only 5.22e-15. The similar shifts largely cancel in D. For density the individual changes also exceed the model separation. These paired comparisons alone cannot establish convergence of either field. Further thermal tests should refine time again and track each field separately.

This short test uses gas alone on fixed grids. It includes no CDM halo, stellar or AGN feedback, or enrichment. It cannot distinguish LCDM and QUMOND in galaxies.
