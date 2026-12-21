# Native rotation curves in three larger FIRE-2 systems

Select m12i, m12f and m12m as a group before opening these data for
this analysis. These are the three Milky Way mass systems in the
original public release. Use snapshot 600 from the single-host Core
[archive](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/)
and check the catalogue masses against [Wetzel et al. Table 1](https://arxiv.org/pdf/2202.06969).
The earlier [halo example](fire_ngc5105_plan_2026-12-21.md) used m12r
and m12z. The [eight lower mass systems](fire_monopole_2026-12-21.md)
have already informed the analysis. This new test concerns the native
halo of each galaxy, without adjusting any mass or length.

## Prespecified measurements

* Verify all header counts, mass and position units, centre and coarse
  particle clearance. Require at least one million high-resolution dark
  particles within the catalogue radius. Use the 20 kpc sphere of stars,
  gas and dark matter in the original three periodic boxes. Recheck
  the 96 kpc box with a 30 kpc cut if free of coarse particles.
  Fix the plane from the angular momentum of neutral gas within 10 kpc.
  Use 250 pc Gaussian smoothing and the archived QUMOND solver.
* Tabulate the mean inward midplane acceleration, circular speed and
  neutral gas streaming speed in 0.5 kpc rings centred at 0.75 through
  17.75 kpc. Compare the native Newtonian baryon plus dark field with
  QUMOND on the same baryons. The main statistic is the signed
  log10(native/QUMOND) acceleration difference averaged over six
  radii 7.25–9.75 kpc with equal weights. Report the full radial
  curve and the largest absolute speed difference at 3.25–15.75 kpc.
* With a 1 kpc step measure log10(g) at the central ring minus its
  linear interpolation in log radius from the two neighbours.
  This removes power laws. Pick just one centre per galaxy at
  3.25–15.75 kpc by largest absolute baryonic contrast on the
  512³ mesh, breaking ties inward. Compare the signed contrasts of
  both force models and the acceleration inferred from the streaming
  speed at that same centre. Report the 2 kpc step as a check.
  Do not move to a new feature after inspecting the halo or velocities.
* Report signs on all three meshes and in the wider source aperture.
  Flag changes of more than 5% in any acceleration. For streaming
  require positive rotation and at least 100 effective neutral gas
  elements at each contributing ring within 1 kpc of the plane.
  Show failed checks and missing cases. Galaxies are the units.
  These are intrinsic diagnostics with ideal centres and orientations.

The stored matter evolved in ΛCDM. We solve a static QUMOND field on
each baryon distribution. We cannot infer QUMOND galaxy formation or
a preference from independent observational data from this exercise.
