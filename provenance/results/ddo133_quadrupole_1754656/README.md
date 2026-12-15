# A positive halo quadrupole at fixed DDO 133 radial force

Grammar job 1754656 used [revision a9fdf7a](https://github.com/kjhan0606/LagRamses/tree/a9fdf7a6ef8aa5083184a74476541848e869388c).
The [spherical experiment](../ddo133_shellbeam_1754629/README.md)
defines the common radial force, nine geometries, gas histories and
two beam models. The halo monopole reproduces the QUMOND mean
acceleration at all 147 simulated radii. No measured velocity enters.

## Density and field

Multiply the positive spherical density by

    1 + sin²θ Re[c(r) exp(2iφ)].

The complex coefficient is constant in either one or four zones
between 64 and 210 arcsec and vanishes elsewhere. Its modulus is
bounded by 0.30, an illustrative stress test. The perturbation
preserves enclosed mass at every radius, has zero mean radial force
in the plane and leaves at least 70% of the spherical density at
each point. The imposed distortion rotates with the same pattern
and ramp as the disc. No collisionless equilibrium is assumed.

For D = 4πGρ/3 in each spherical shell define the interior and
exterior moments

    I(r) = ∫₀ʳ D(s) c(s) s⁴ ds
    O(r) = ∫ᵣ^∞ D(s) c(s) ds/s.

The degree-two Poisson solution in the midplane has complex
potential amplitude −3/5 times (I/r³ + r²O). Direct differentiation
gives radial acceleration 3/5 times (−3I/r⁴ + 2rO) and the
azimuthal coefficient is −2i times the potential divided by r.
The code integrates constant-density shells analytically, checks
the radial derivative between knots and verifies that summing the
four zone bases gives the single zone field.

## Comparison

The [coefficients](products/quadrupoles.csv) minimize the squared
residual of the complex radial and tangential order-two acceleration
over the gas grid, relative to QUMOND minus Newtonian baryons.
Each view gets its own fit. A convex first-order gap tests optimality.
The target is known to the fit. A cosmological halo has no guarantee
of following the fitted phase or radial variation. Matching the
forcing need not minimize a particular velocity statistic.

The [audit](products/audit.csv) indexes 72 perturbed trajectories and
one spherical replay. In the [centroid array](products/centroids.npz)
each successive block of twelve audit rows labels one trajectory.
The remaining axes follow the spherical experiment. The replay must
match the previous reference centroids to 1e-10 km/s.

The [individual distances](products/matches.csv) compare six-ring
velocity coefficients at fixed geometry, gas profile and boundary
condition. The halo can select its closest age independently. Columns
ending in _same retain equal ages. The [summary](products/summary.csv)
reports the extrema over 36 configurations at each QUMOND age and
the median of the paired four-zone to spherical distance ratios.
Third retains the complex third harmonic, joint includes first and
third, and local removes smooth trends in both. All distances are
in km/s and omit measurement noise.

## Results

At the reference orientation the single zone requires a density
contrast of 0.266. The four-zone fit reaches the 0.30 cap in three
zones. The relative order-two force residual is 0.658 with one zone
and 0.540 with four. The best fit may change if the cap, radial
basis, outer truncation or forcing pattern changes.

For a 60 Myr QUMOND source, the natural beam yields the following
distances over 36 configurations with free halo age.

| Metric | Spherical | One zone | Four zones | Median paired ratio, four to spherical |
|---|---:|---:|---:|---:|
| Third | 1.941–2.563 | 0.700–0.912 | 0.767–0.958 | 0.384 |
| Joint | 2.344–3.385 | 1.706–1.855 | 1.010–1.307 | 0.407 |
| Local | 0.320–0.366 | 0.266–0.286 | 0.208–0.269 | 0.675 |

At all twelve sampled ages the four-zone fit reduces the natural-beam
joint distance in every paired configuration. The median ratio is
0.671 at 120 Myr. At 60 Myr the robust beam gives a median ratio of
0.423. Improving the force fit alone does not guarantee a smaller
third-harmonic discrepancy, as the one-zone results illustrate.
The comparisons demonstrate flexibility within a constructed halo
family. They do not constrain how often such halos form or what
the observed galaxy prefers.
