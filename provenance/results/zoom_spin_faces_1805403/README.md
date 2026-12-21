# Does the lagRamses flux calculation change the torque estimate?

The gravitational contribution dominates at both trial intervals. In
QUMOND the rms change due to fluxes is below 0.60% of that due to
gravity. The gravitational contribution to the growth of ⟨|**j**|²⟩
increases when we remove the longest waves. In the Newtonian gas
control the flux fraction stays below 0.13% and the gravitational
contribution decreases when we remove those waves.

| QUMOND window | Full flux fraction (%) | Cut flux fraction (%) | Full gravity projection | Cut gravity projection |
| --- | ---: | ---: | ---: | ---: |
| 434 | 0.599 | 0.415 | 0.459 | 1.370 |
| 451 | 0.575 | 0.403 | 0.758 | 1.534 |
| 470 | 0.559 | 0.351 | 3.358 | 9.298 |

The table uses Δt = 0.0425. Halving the interval changes the fractions
by less than 0.002 percentage points. The rms difference between the
flux and centred estimates stays below 0.06% of the rms gravity term
for each case. This bound uses gravity as the denominator. The relative
error in the much smaller transport term can be larger.

## Method and limits

We use the first 512 of the 8192 random positions in the
[gas angular momentum analysis](../zoom_spin_torque_1805378/). For each
of the four gas-only outputs at z ≈ 49 we sample 955112 unique cells to
supply the stencils for 31554 octs. All three windows use the original
size. The ΛCDM estimate in the earlier analysis still uses centred
differences for the hydrodynamic terms.

We link a small [Fortran driver](../../tools/zoom_spin_faces.f90) against
the original object files from the QUMOND and Newtonian gas runs. Both
use the same executable. We use the original MUSCL reconstruction,
minmod slopes, HLLC solver, gravitational predictor and positivity
limiter. The driver sums flux differences over the six faces of each
cell. We apply half a gravity impulse before the flux update and half
after it, using the updated gas mass for the second impulse. The force
stays fixed. Each interval starts afresh from the saved state.

The code checks that a uniform state at rest stays unchanged. It also
recovers the previous angular momentum and gravitational torque vectors
at the sampled sites. We recompute **j** about the changing centre of
mass after each substep. The changes from the two impulses and the
fluxes sum to the total change to numerical precision.

In [face.csv](face.csv), `ratio` divides the rms rate due to the face
fluxes by the rms rate due to gravity. The columns ending in `_proj`
give the mean dot product of the initial **j** and each rate, in
(proper kpc km/s)² per Myr. The fluxes include pressure. The comparison
uses fourth-order centred differences on the same 512 positions.
`kick_change` compares the two gravity impulses together to the
instantaneous torque. The two trial intervals are in code time units.

The largest reported Courant number is 0.00615. The limiter reports
zero modified faces in its counting convention. This check covers
smooth early gas. It does not test strongly limited flows, evolving
gravity, mesh refinement boundaries or a time integral of the torques.
No galaxy has been identified from these windows.

Grammar job 1805403 used revision 4ff11698b and wrote no simulation
outputs. Verify the files here with `sha256sum --strict -c artifacts.sha256`.
The original files are in
`/gpfs/kjhan/RAR_QUMOND/analysis/zoom_spin_faces_1805403`.
