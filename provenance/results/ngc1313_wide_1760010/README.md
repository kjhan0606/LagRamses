# NGC 1313 under two stellar apertures

[The LVHIS screen](../lvhis_na_1759984/README.md) identified 13 overlapping triples with a spacing of 112 arcsec. All results here concern those exploratory apertures. [Inputs](../ngc1313_inputs/README.md) and [field calculation](../../tools/ngc1313.py).

The first job 1759997 stopped because the 421.3 arcsec stellar ellipse crosses the edge of the IRAC mosaic. At the 300 arcsec aperture, compare the original restoration with the padded procedure using identical aperture pixels. At 421.3 arcsec, use the mean of available light in each thin annulus for the missing area and normalize to the P3 aperture flux. This continuation cannot constrain asymmetries in the missing sky area. The two apertures can share photometric biases and do not bound all possible mass maps.

Use each map's native sky positions relative to the LVHIS and S4G origins. Adopt 4.07 Mpc, an inclination of 51 degrees and position angle 14 degrees. Include positive H I intensities with a helium correction. Molecular gas is absent. The 256³ periodic Newtonian and QUMOND reference solves have a 64 kpc box and exponential heights of 0.30 and 0.20 kpc for stars and gas. The spherical NFW contribution cancels in the opposing-ray difference. This control cannot represent the full halo population. No observed velocity data, AMR evolution or hydrodynamic snapshots enter.

## Uniform frame check

For each opposite pair, write the two inward radial baryonic accelerations as m + d and m − d. A constant frame vector adds its projection to d and preserves m. The [linear program](../../tools/n13bounds.py) minimizes the maximum absolute shifted d divided by m over 33 pairs in each triple. With optimum t below unity the minimum maximum discrepancy is log10((1+t)/(1−t)). If any m is nonpositive or t reaches unity, no such frame has strictly inward forces everywhere. Check the dual bound and repeat from centre-subtracted fields. Each triple can select its own vector, so passing is a necessary condition for a common physical frame. This operation does not change the mass maps or solve for a MOND external field.

## Field measurements

| Stellar aperture | Minimum raw discrepancy | Minimum with any uniform frame | Middle radius at frame minimum |
|---|---:|---:|---:|
| [300 arcsec](ngc1313_1760006/screen.csv) | 0.09270 dex | [0.05732 dex](n13bounds_1760010/1760006/bounds.csv) | 424 arcsec |
| [421.3 arcsec](ngc1313_1760007/screen.csv) | 0.10229 dex | [0.06631 dex](n13bounds_1760010/1760007/bounds.csv) | 424 arcsec |

The wider aperture extends 6.46 per cent of its area outside the image. This part receives 1.53 per cent of the restored flux. All 13 triples fail the 0.05 dex cut in each of eight source configurations, even allowing an optimized uniform frame. These results apply to the adopted geometry and map discretization. They cannot establish which gravitational law fits observed rotation.

## Normalization check

The map integral of 450.0 Jy km/s is 8.4 per cent below the 491.3 Jy km/s in LVHIS Table 6. The discrepancy has not been localized. [Grammar 1760024](../../tools/n13flux.py) allowed a uniform gas multiplier f between 1 and 1.091779 and a stellar mass-to-light ratio u between 0.5 and 0.7. Newtonian superposition recovers both contributions from the two stellar runs at fixed gas. Dividing the fields and the free frame vector by f leaves the mismatch unchanged, reducing the two normalizations to the single ratio u/f. A bisection in mismatch tests linear feasibility in this ratio and the frame vector. This calculation uses only the Newtonian field.

The minimum discrepancies remain [0.05732 dex](n13flux_1760024/1760006/summary.txt) and [0.06631 dex](n13flux_1760024/1760007/summary.txt). At the published integral alone the corresponding minima at u = 0.7 are 0.05994 and 0.06862 dex. A global normalization cannot supply missing spatial structure. The smallest margin over the cut is only 0.00732 dex. Mesh, beam, missing gas and orientation effects have yet to be bounded. Keep observed velocities sealed.

Each job directory includes the revision, script, input hashes and local artifacts. Verify with sha256sum -c artifacts.sha256 within each directory. Parent manifests refer to the original files on the cluster.
