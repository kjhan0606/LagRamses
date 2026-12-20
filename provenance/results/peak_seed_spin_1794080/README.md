# Initial velocity and gas angular momentum in the l_PP region

The five [runs](sources.txt) cover the same central 128³ tagged leaf
cells at level 14. We use physical distances and peculiar velocities
and measure the mass-weighted mean of
**(r − r̄) × (v − v̄)** in kpc km/s. Both means use the same weights
as the moment. A uniform boost therefore cancels. The Eulerian
spheres have fixed comoving radii. Gas can cross the boundary, so
a change between epochs includes transport.

We compare QUMOND (q) with Newtonian baryons (n) at the same initial
density and velocity. The qs and ns runs replace the initial gas
velocity with the ΛCDM gas velocity plus one constant offset. This
experiment breaks the primordial density–velocity relation. We
subtract vectors before taking norms. The interaction measures
(qs − ns) − (q − n). The full comparison uses q − l, where l includes
CDM, a different gas density field and a different expansion history.
The endpoint matches scale factor across models. Elapsed proper times
can differ.

For the tapered sphere the window is w = max(1 − r²/R², 0)³.
The volume estimate drops the density factor from the weights.
As a check on sampling, define ψ = R² max(1 − r²/R², 0)⁴ / 8.
In the continuum −∇ψ = **r** w. We also evaluate the volume moment
by replacing **r** w with −Dψ for two centred derivative orders.
By summation by parts this gives the weighted integral of ψ curl **v**
divided by the integral of w. Both stencils stay inside the measured
cube. The code checks this identity on random and analytic flows
and tests translation and bulk invariance on a rigid rotation and a
potential flow. The two derivative orders share the same cells and
cannot establish convergence with mesh refinement.

## Unit and input checks

Grammar 1794065 stopped on a 0.184% mismatch in comoving length.
The initial analysis used a standard Mpc for the GRAFIC grid.
The [runtime patch](../../../patch/cuRamses/units.f90) uses
3.08 × 10²⁴ cm for one Mpc in both the length and time conversions.
Job 1794080 uses that convention for the initial grid too. It checks
the two scales in each snapshot separately to relative tolerance
10⁻¹² and applies the original 10⁻⁶ tolerance to comoving cell sizes
across epochs. The length and time factors cancel for velocities.
The [reader checks](../astra_velocity_reader_1782424/) establish the
initial velocity convention. The run files are unchanged.

The script verifies every selected initial field against its original
manifest and tests the initial paired nulls. It independently recovers
the three density and three velocity rms differences from
[1782520](../peak_velocity_fourway_1782520/) in the inner 96³ cells.
The full input manifest references files in the Grammar job directory.
The artifact manifest covers the small files archived here.

## What changes after the first steps?

The endpoint is a = 0.01007596192, with a physical cell width of
0.09113069 kpc. The initial scale factor is 0.01000000. The table
gives the norms of mass-weighted vector differences for the tapered
spheres. The last three columns refer to the endpoint.

| Radius in cells | Initial q − l | Final q − l | q − n | qs − ns | Interaction |
|---:|---:|---:|---:|---:|---:|
| 16 | 0.00431249 | 0.00435693 | 7.15e−12 | 1.51e−7 | 1.51e−7 |
| 32 | 0.01008123 | 0.01021334 | 2.94e−11 | 1.73e−7 | 1.73e−7 |
| 48 | 0.00683378 | 0.00700179 | 6.89e−11 | 1.60e−7 | 1.60e−7 |
| 60 | 0.01368302 | 0.01412101 | 1.13e−10 | 1.40e−7 | 1.40e−7 |

The initial fields already differ substantially at every radius.
At 60 cells, giving the gas the ΛCDM velocity field while keeping the
baryon-only density yields an initial moment of 1.01e−6, compared
with 0.01368 for the ΛCDM gas. The residual spatial range of the
velocity offset is at most 1.91e−6 km/s per component. The initial
density weighting matters even when the velocity patterns agree.
At the endpoint the corresponding qs − l difference is 0.01375.
These comparisons do not isolate the effect of the CDM potential.

The small response to changing gravity depends on the initial flow.
It also requires numerical caution. At 60 cells the original q − n
volume moment is 9.61e−11. The second and fourth order curl estimates
give 2.19e−12 and 9.61e−11. The exchanged pair gives 9.01e−8 in
volume and 9.02e−8 and 9.01e−8 from the two stencils. A sharp
sphere changes its mass-weighted response from 1.40e−7 to 2.81e−7.
The sharp and tapered windows weight different gas. Neither can
establish a resolved torque or a prediction for a galaxy rotation
curve. A later comparison should track the material that reaches
the galaxy and test convergence at the radii of interest.

[All vector components](summary.json) and [norms](report.txt)
include both windows, both epochs and all five runs.
