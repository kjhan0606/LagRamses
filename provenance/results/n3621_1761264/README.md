# Conditional opposing-ray acceleration test in NGC 3621

Grammar 1761264 at dcfdc8c4 used the [five surviving triples](../lvhis_origins_1761157/README.md). The [screen](../../tools/n3621.py) tests only Newtonian baryonic acceleration. It uses no velocities or halo fits.

## Model

Use the [main H I component](../lvhis_flux_1761199/README.md) with helium, no molecular gas and no adjustment to the reported flux. The stars follow [signed W1 annular profiles](../lvhis_light_1761248/README.md). For each centre take the median and clipped estimators, shift each coherently by zero or ±1 sector MAD and use W1 mass-to-light ratios 0.5 and 0.7 as sensitivity choices. Preserve the signed total by debiting each negative outer bin against its inward neighbour, working inwards. Represent each resulting annulus at its midpoint with 2048 azimuth samples. The profile is truncated at 984 arcsec. Axisymmetry suppresses all odd stellar structure. Real stellar asymmetries could raise or lower the inferred mismatch.

Work in angular coordinates. Divide all masses per squared Mpc of distance by the squared physical length of one arcsec at one Mpc, in pc. Multiply the vector kernel by G in SI per solar mass per square parsec. Distance cancels at fixed angular smoothing. Deproject the H I pixels at 75 degrees using an east-of-north position angle of 167 degrees. Use 3 by 3 subpixels with an 8 arcsec mesh and 6 by 6 with 4 arcsec. Both use cloud-in-cell assignment, isolated linear convolution and bilinear sampling. Verify a central point mass. A common Plummer length of 16 or 32 arcsec is a numerical sensitivity choice. It cannot replace a resolved vertical density law or correct the observed beam.

## Criterion

For each three-ring combination take the maximum absolute log ratio of inward accelerations across 33 opposing pairs. Report raw values and the [minimum over constant frame accelerations](../../tools/n13bounds.py) separately. Each triple can have a different frame, so the latter is an optimistic bound. Fields are in m/s². The 96 combinations per triple and mesh are deterministic alternatives sharing observations. No statistical weighting, observed kinematics, QUMOND prediction or independent sample is implied.

## Results

On the 4 arcsec mesh only the 312, 616, 920 arcsec triple reaches a raw mismatch below 0.05 dex in any tested case. Its range is 0.04934–0.07962 dex. The free-frame range is 0.02893–0.04870 dex. Each of the other four triples fails even in its best raw case and straddles the threshold with a free frame. The [8 arcsec estimates](limits.csv) preserve this pattern. A freely optimized frame does not define a physical origin. Test centre subtraction before assessing viability.
