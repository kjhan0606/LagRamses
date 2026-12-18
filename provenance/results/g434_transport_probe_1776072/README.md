# Uniform periodic gas and a one-step transport test

Grammar 1776039 and 1776046 stopped in the first Newtonian Poisson
solve for constant gas density. The second attempt used the Group 434
binary. Its ordinary subtraction of the volume-weighted mean and the
second projection of the source can leave a tiny constant. A constant
nonzero source violates periodic compatibility irrespective of amplitude.

Commit 11f703c0 compares the global minimum and maximum before forming
the source. Equal values give exactly zero. There is no amplitude
threshold, and the usual nonuniform calculation and solver tolerances
are unchanged. The two extrema add global reductions. The test relinks
the changed source construction into the original Group 434 runtime
with its other objects unchanged. It exercises one MPI rank only.

Job 1776060 completed the initial six transport cases. Job 1776072
repeated them and added QUMOND uniform gas and both gravity laws
with a small perturbation. Each run used one step at z = 49 on
periodic L3-L5 AMR, HLLC and gas alone. No snapshots or backups
were requested or produced. The script checks the cell geometry,
the time interval, mass conservation and the initial force.

* Constant flow at 8 km/s has zero initial acceleration with either
  force law. The maximum fractional density change is 4.44e-16.
* A cell-averaged cosine density perturbation of amplitude 1e-8
  gives peak force components of 2.296e-12 (Newtonian) and 3.059e-8
  (QUMOND) in code units. Only QUMOND produces phantom density.
* The sine velocity test starts at uniform density. We compare the
  change in density to the initial derivative from the continuity
  equation times the step. This is a first-order reference in time.
  With constant injection, the maximum error is 1.787e-5. With
  minmod interpolation it is 7.140e-6. The corresponding volume RMS
  errors are 4.021e-6 and 3.966e-6. Adding either sign of a 16 km/s
  bulk velocity changes the response by 2.991e-6 RMS relative to the
  unboosted field in absolute density contrast units.

These small-box measurements motivate a spatial convergence study.
They do not establish the cause of the full zoom interface feature.
The production interpolation setting is unchanged. The source and
executable hashes in inputs.sha256 refer to the isolated Grammar run.
