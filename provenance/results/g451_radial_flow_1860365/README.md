# Radial gas velocities on common spheres in G451

The [ring measurements](../g451_centre_rings_1860326/) use gas angular
momentum to define a plane in each model. To remove the choice of
plane, we sampled spheres at identical coordinates in both zooms.
The two choices of centre maximize the hydrogen number density in
ΛCDM or QUMOND within the [2,015 original cells](../g451_region_history_1860287/).
We chose the centres anew at each output. We did not track the same
parcel of gas through time.

For each sphere we subtract the bulk peculiar velocity of the gas
within 2 proper kpc in the same model, project along the outward
normal, and average with weights proportional to solid angle times
gas density. We also compute a solid angle average without the gas
density factor. A constant bulk velocity cancels from the latter
average. We verified the cancellation to an absolute tolerance of
1e−12 km/s. We integrate in the cosine of the polar angle with
Gauss–Legendre weights and use uniform azimuths. The two quadratures
have 12 × 24 and 24 × 48 directions. Multiple directions can sample
the same cell. Angular refinement does not test the spatial accuracy
of the simulation.

## Spheres centred on the ΛCDM peak at redshift 58.832

Velocities are density weighted in km/s with 1,152 angular samples.
Radii are proper kpc. We add H(a)R to the peculiar velocity to obtain
the proper radial velocity relative to the local bulk motion.
The expansion rate in km/s per proper kpc is 17.49694 for ΛCDM
and 6.92237 for QUMOND. We use the matter, curvature and cosmological
constant terms recorded by each simulation.

| Radius | ΛCDM peculiar | QUMOND peculiar | ΛCDM proper | QUMOND proper | Distinct cells per model |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.25 | −1.068 | +0.00515 | +3.31 | +1.74 | 50 |
| 0.5 | −1.857 | +0.01032 | +6.89 | +3.47 | 170 |
| 1 | −3.312 | +0.02068 | +14.18 | +6.94 | 542 |
| 2 | −5.919 | +0.04182 | +29.07 | +13.89 | 984 |
| 4 | −9.106 | +0.08298 | +60.88 | +27.77 | 1080 |
| 8 | −9.313 | +0.16661 | +130.66 | +55.55 | 1120 |

At the ΛCDM peak the mean peculiar velocities have opposite signs
at every radius and all three epochs for both quadratures and both
weightings. The result depends on the selected position. At the
QUMOND peak the ΛCDM peculiar velocity varies in sign with radius at
the last epoch. At 0.5 kpc the two angular resolutions even disagree
on the sign of the small density-weighted ΛCDM velocity there.
The mean proper radial velocity is positive for both centres at all
sampled radii and epochs. Inward peculiar motion alone cannot
establish net contraction of the gas or identify a forming disc.

## Verification

Grammar 1860357 stopped at the existing velocity unit check before
reporting any measurement. The nominal box length of 25 comoving
Mpc/h differs from the header value of 24.99999983590096.
Job 1860365 used the recorded length, checked the header against
the text metadata, and passed the original unit test. The job
also checked an analytic velocity field containing translation,
rotation, and radial flow with a dipolar density variation.
The [full results](spheres.json) use the outer key for the model
providing the gas and the inner key for the model selecting the
centre. The codes l and q refer to ΛCDM and QUMOND. The manifests
refer to <code>/gpfs/kjhan/RAR_QUMOND/analysis/g451_radial_flow_1860365</code>.
The [reader](../../tools/g451_radial_flow.py) created no new
simulation outputs.
