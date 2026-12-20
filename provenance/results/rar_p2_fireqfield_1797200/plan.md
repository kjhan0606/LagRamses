# Prospective test of matched acceleration differences in FIRE-2 m11q

The previous m11q work used its mass profile, dark matter forces and
mock velocities in another galaxy's baryon distribution. We selected
this remaining m11 Core system because it was outside the five native
kinematic examples, and its [mass census](results/rar_fire_qmass_1795685/)
shows no low resolution particles within 20 kpc. The test below concerns
its own gas. It is independent of m11b as a host, though both share a
simulation model. No WALLABY velocity data enter the study.

Before inspecting the m11q velocity field, fix the following choices.

* Snapshot 600, tracked centre and velocity, same 20 kpc mass aperture,
  neutral proxy, 10 kpc gas axis and 250 pc Gaussian density filter.
  Compute all three fields on the same 512³ and 256³ grids in a 64 kpc
  periodic volume and a 384³ grid in 96 kpc. Use the [previous force and
  kinematic checks](fire_kinematic_selection_plan_2026-12-21.md). Each
  sampled radius needs positive inward acceleration, effective count
  at least 100 and less than 5% change on each force check.
* Select pairs before ranking either gravity model. On the 20 ring
  centres from 0.75 to 10.25 kpc require a separation of at least
  2 kpc and |Δ log₁₀ gbar| ≤ 0.03 dex on every grid. Report all pairs.
  The exploratory outer group in m11b had both radii above 7 kpc.
  Apply this same fixed boundary to m11q. Report zero pairs if necessary.
* Use eight azimuths from 0° to 315° at 45° spacing, inclination 60°,
  100 pc pixels and a 1 kpc Gaussian beam. Repeat at 2 kpc.
  Use the brightness coverage, common receding side and residual
  threshold of 0.20 defined in the earlier projected rotation test.
  Report the number passing before the dynamical comparison. Exclude
  no direction from the diagnostic tables on the basis of its ranking.
* Forward project both circular predictions through the same cells,
  beam and velocity estimator. Compare full curves over at least five
  supported rings. For positive speeds measure D = log₁₀(gouter/ginner)
  and report the signs of the measured D and both predictions. Report
  failed support and nonpositive speeds. Compare RMS errors in D on
  common valid pairs for each direction and give the counts.
  Do the outer pairs in regular views show decreasing acceleration in
  the gas and total field but increasing acceleration in QUMOND?
  Require all three force grids to agree on the predicted signs to
  describe the reversal as stable. No qualifying regular view or pair
  means the test is inconclusive. Do not relax cuts to obtain an example.

This is an initial noiseless check in a second host. Repeating views
does not increase the number of independent galaxies. The 20 kpc mass
boundary, gas pressure and the use of simulated emissivity remain
limitations. No galaxy evolved in QUMOND in this external sample.
