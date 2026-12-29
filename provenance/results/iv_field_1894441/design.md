# External field response in fixed FIRE-2 galaxies

Use the [eight archived hosts](results/rar_fire_mwbase_1799890/) to
test whether gas streaming can be distinguished from a direct change
in the QUMOND field before using the statistic in live cosmological
zooms. No new selection by force, streaming or external field response.

Use the two windows of the earlier [projection experiment](fire_mwtest_split_2026-12-21.md).
The six inner radii run from 7.25 to 9.75 proper kpc and the eight
outer radii from 10.25 to 13.75 proper kpc at intervals of 0.5 kpc.
Compute D as the mean log10 residual from the empirical RAR in the
outer window minus the mean in the inner window. Give rings equal
weight within each window. Require every ring in both windows.
Record whether the outer geometric mean of the baryonic acceleration
falls below the inner mean. These are fixed radii, without a requirement
to span the MOND transition.

Keep the gas, stars and dark matter within 20 kpc of the tracked
centre fixed. Use the angular momentum of the neutral gas proxy
within 10 kpc for the disc normal. Subtract the field at the centre.
Report median radial forces as in Paper IV and azimuthal means for
comparison with previous profiles. Use 256 angles in the midplane.
Use the same neutral proxy and selection as the archived rotation
curves. Require positive streaming and at least 100 effective
gas samples in every ring to report a streaming contrast.

Recompute the QUMOND source with a constant Newtonian vector of
0.003 or 0.03 times a₀ along both signs of each of three axes in
the disc frame. Hold the Newtonian tidal gradients fixed. Compare
D at the two strengths along each direction. Use the six-direction
mean as a summary and report the full range. Directions sampled
in one galaxy do not count as independent galaxies. Check the
zero-field solution against the archives and the external solver
against a separate discrete reference. The constant acceleration
cancels for the fixed Newtonian halo. A live halo may respond
differently. No QUMOND gas velocity is predicted here.

The primary grid is 256³ in a periodic 64 kpc box with a 0.25 kpc
Gaussian smoothing length. Use m11b to test volume and resolution
against the earlier external-field study. A larger 96 kpc box
uses 384³ cells and a finer 64 kpc box uses 512³ cells. Neither
test measures the missing contribution from outside the cutout.
