# Which part of the G451 RAR can we compare at two resolutions?

The first interval where the two level-13 discs rotate at low baryonic acceleration may lie beyond the well resolved part of the zoom. The earlier spherical counts end at 8 proper kpc, while the rotation curves extend to 20.87 kpc. We now measure the enclosed CDM mass in coarse particles at each sampled radius. We also ask whether both resolutions support the same range of baryonic acceleration in projection.

## What the archived output shows

The [earlier census](../g451_overdensity_1911018/resolution.json) measured the **same ΛCDM mass distribution** around two gas peaks at redshift 48.9821. The table gives the particle counts within 8 proper kpc. We [copied the values](reference.json) from that archived calculation after verifying its file digest.

| Centre | Finest CDM particles | Coarser CDM particles | Coarse fraction of CDM mass |
| --- | ---: | ---: | ---: |
| ΛCDM gas peak | 477,060 | 0 | 0 |
| Coordinates of the QUMOND gas peak | 351,907 | 1,821 | 3.975% |

Neither model had formed stars. The second row uses the ΛCDM particles at the indicated coordinates. The QUMOND simulation contains no CDM. These counts illustrate how the choice of centre affects the contamination test. They give no evidence for a galactic rotation curve or a difference between gravity laws.

Grammar job 1919252 will [recount](../../tools/g451_purity_replay.py) these particles from the ΛCDM checkpoint. The analysis must reproduce the counts and mass fractions for six spheres around each peak before it reports the values at 12, 16 and 20.87 kpc. The new check does not change the earlier snapshot or the initial conditions.

## The first stellar comparison

The [observer](../../tools/g451_first_rar_observer.py) follows the original registration 1919174 through the recorded Slurm dependencies. Job 1919251 waits for that registration. Each later step runs after a specific upstream job and checks its receipts. A completed comparison must identify the four writers, the paired L13 measurement and its projected rotation curves. The [analysis](../../tools/g451_joint_rar.py) then checks the native manifests and reuses the L13 projection. It projects the corresponding L12 gas in each stellar frame when a common interval is available.

For each cosmology, the two independently selected stellar centres must pass the spatial association test. Each radial segment must lie on a declining branch in all three reconstructions of the baryonic field. We intersect these acceleration ranges across both cosmologies and both resolutions, below the reference acceleration. The four radii can differ. We require a common inclination. Because the azimuthal origins depend on the individual spin axes, the range varies the available position angles independently.

At each endpoint and the midpoint in log acceleration we report the median projected difference in the sense QUMOND minus ΛCDM and the change between resolutions. The extrema of each interpolated difference occur at the endpoints because we interpolate linearly in log acceleration. The resulting range describes the sampled viewing directions, reconstruction choices and two resolutions. It is not a statistical confidence interval.

The [particle census](../../tools/g451_radial_purity.py) uses the masses implied by the initial hierarchy at each resolution. It checks the periodic distance from each stellar centre, counts positive-mass stars, verifies the outermost count against the original stellar profile and rejects any CDM in QUMOND. We flag every interval enclosing a coarser CDM particle at either outer ΛCDM endpoint. An empty coarse count does not exclude tidal forces from outside the aperture. A matched interval alone cannot establish convergence or common ancestry.

If no interval qualifies, the observer records why. The hydrodynamic integrations keep their original stopping conditions. The [queue](queue.psv), [submission records](submitted.psv), [scheduler checks](preflight.json) and [script hashes](scripts.sha256) document the two additions. The [144 regression tests](all-tests.log) include a four-file particle fixture, and [20 checks](staged.log) ran in isolation. Both additions read existing outputs and write no RAMSES snapshots or backups.
