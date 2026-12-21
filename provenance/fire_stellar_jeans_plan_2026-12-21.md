# Can stellar motions recover the difference in vertical gravity?

This follows the [off-plane force test](fire_zforce_plan_2026-12-21.md).
We saw early positive force differences for m11b, m11c and m11d.
Use all eight hosts with their original stars at snapshot 600. Project
on the neutral gas axis within 10 kpc. The stars evolved under Newtonian
gravity in the simulations. This test examines the stationary vertical
Jeans equation on a single snapshot. No external galaxy data enter.

Use cylindrical windows centred at 4.25, 4.75, …, 10.25 kpc. Set
B = w((R−R₀)/a) w(z/h), w(u) = max(0, 1−u²)³, a = 1.5 kpc,
h = 3 kpc and repeat for h = 2 and 4 kpc. Define Z as the mass
mean of z weighted by B. Hold Z fixed in the test function
F = (z−Z)B. Thus a uniform vertical acceleration drops out.
All sums below weight stars by their mass and divide by ΣmB.

* Gravity is J = −Σm F a_z / ΣmB, in (km/s)².
* The stationary prediction is T = Σm v_z (v_R ∂R F + v_z ∂z F) / ΣmB.
  This follows by differentiating Σm F v_z in a fixed orientation.
  Report the term in v_R separately. Repeat after subtracting the
  stellar bulk velocity inside 8 kpc from the archived velocities.
  Compare T to the native force with and without the radial term.
* Evaluate the Newtonian and static QUMOND forces at the actual stars.
  For additional controls replace the dark force at each position
  by a spherical force with radial magnitude p(s) and by the actual
  dark force times p(s)/d(s). Here s is spherical radius, p is the
  midplane QUMOND excess and d the midplane dark force. Interpolate
  the same radial profiles linearly. These controls only compare shapes.
* Require at least 100 effective stellar masses under B, the original
  radial eligibility, positive radial excess and dark force over the
  sample, and positive values of all four J with less than 5% change
  under each grid test. Do not select by the sign of T. Compare
  |T−J_native| with half the absolute native to QUMOND difference.
  Report the fraction passing, median fractional errors and whether
  T is closer to the native or QUMOND value. Count overlapping windows
  for diagnostics and give medians for each host separately.

The velocity terms use the original peculiar velocities. The residual
includes time dependence, sampling variation, missing external mass,
frame conventions and force reconstruction. It cannot measure
disequilibrium alone. We do not treat the stars as observations or
infer an observational significance.
