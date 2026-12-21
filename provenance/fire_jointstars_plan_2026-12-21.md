# A joint test of vertical and radial stellar motions

The [vertical experiment](fire_stellar_jeans_plan_2026-12-21.md)
showed that the native vertical force can differ substantially from
QUMOND. The dark and QUMOND radial forces also differ. Test how much
information remains after eliminating one dark normalization per
stellar window. Use the same eight galaxies, windows, axes and cuts.
We have seen their individual vertical results. This extension is
exploratory. All stellar motions come from the Newtonian simulations.

Use the stationary stellar momentum equation in Cartesian coordinates.
For each component i set F_i = (x_i − C_i) B where C_i is the centroid
under mass times B. Define J_i = −Σm F_i a_i / ΣmB and
T_i = Σm v_i [B v_i + (x_i−C_i) v·∇B] / ΣmB. Centering removes
uniform acceleration. Hold C fixed when taking spatial derivatives.
Sum the two in-plane components to give J_R and T_R. Include both
in-plane velocity components and all boundary terms. The perpendicular
component must recover the archived vertical moments.

Let b, d and p denote baryons, simulated dark matter and the excess
in the QUMOND solution. With α = J_z(d) / J_R(d), compute

    D(X) = X_z − J_z(b) − α [X_R − J_R(b)].

D vanishes for the native force and for any rescaling of the dark
field. The QUMOND prediction is J_z(p) − α J_R(p). A rescaling that
matches the in-plane moment has amplitude J_R(p) / J_R(d). This
uses one scalar per window. The windows can overlap and require
different amplitudes. We are testing the geometry of the simulated
halo conditioned on the same baryons and tracer, without fitting a
single halo or imposing spherical symmetry.

Use positive in-plane dark and excess terms and positive total
moments. Require the native, QUMOND and matched total moments to
pass the existing 5% grid and box tests. Report the sign of D(Q)
on each grid. Do not cut on T. Measure how often |D(T)| is below
half |D(Q)|, compare to exact in-plane gravity as a control, and
report how often the estimated normalization is negative. Use 3 kpc
as the main vertical half-width. Report both alternate widths and
the bulk-velocity check. Verify the Cartesian expression with an
analytic periodic orbit. No observed kinematics enter.
