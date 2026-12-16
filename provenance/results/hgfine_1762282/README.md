# Sensitivity to deposition spacing

Grammar 1762282 at 788fba1b reruns the [stellar aperture calculation](../hgcore_1762281/README.md) on a 0.5 arcsec lattice. This research made use of data from WSRT HALOGAS-DR1. Observed velocities remain unused.

Source positions and tracer membership are evaluated on the finer lattice. The aperture radii, map inputs, softened kernel lengths, all rays and the common M/L test remain fixed. The [summary](summary.csv) and [case table](cases.csv) use the earlier definitions. In the [comparison](changes.csv), flips count changes of feasibility over the continuous M/L interval and max_d6 is the largest absolute change in the worst opposing mismatch at M/L 0.6. Max_abs is the maximum absolute change of any radial acceleration in units of 10⁻¹⁰ m/s². For that quantity it suffices to check both endpoints since the difference is affine in M/L. Each row covers 16 correlated cases. Two deposition choices cannot establish physical resolution, a preferred frame or an observational error bar.

NGC 4414 changes from 28/32 to 26/32 for the 32 arcsec stellar aperture. Both reversals occur at 8 arcsec softening, where the largest shift in the M/L 0.6 worst mismatch is 0.00376 dex or less. For the isolated system all 32 pass at both spacings throughout M/L 0.5–0.7, with maximum shift below 0.00064 dex at M/L 0.6. The point, 8 and 16 arcsec stellar references remain at zero passes. Unchanged rejection can hide numerical sensitivity. The 8 arcsec aperture with 8 arcsec softening changes by up to 0.08031 dex at M/L 0.6. NGC 2541 still has no passes.

No frame is selected from these scores. Carry the isolated and stellar frames into a finite-thickness field comparison with the kinematics sealed. A pass alone does not identify an observable contrast.

Verify with `sha256sum -c artifacts.sha256`.
