# What limits a q_PP zoom at low redshift?

The [updated density calculation](../peak_qpp_cost_1791391/) uses
the constants linked into the executable and supersedes the hydrogen
densities quoted below. The time and level conditions are unchanged.

Grammar 1791268 sampled completed steps in two running 16-rank QUMOND
calculations. The byte counts and digests in summary.json identify the
log prefixes. After excluding the first interval of each restart, the
median elapsed time per step was 233.115 s for q_PP (10 intervals) and
248.87 s at l_PP (74 intervals). Both still had L14 initial meshes at
z > 90. The estimates below use only the first median.

## Birth of stars and black holes

The L22 startup decks set rar_birth_level to 22. With ordinary cooling
refinement and the default nlevel_collapse of zero, an L21 parent can
produce an L22 child only once a reaches 4^(1/3)/2, or z <= 0.25992.
A lower maximum with birth tied to that maximum has the same problem
if its parent is above L14. The mask also requires a local tracer
fraction above 0.5. No test of the birth history is possible in one
step at z = 99.

For QUMOND, the mean initial gas mass at L14 is 4618.7 solar masses.
At m_refine = 8, a parent needs 36,950 solar masses to refine by gas
mass alone. For an L21 parent, this requires n_H of 3.23, 207 and
3229 per cubic centimetre at z = 0, 3 and 9. Even if the mesh already
exists, the 50 per cent depletion cap requires at least 924 solar
masses for a child to make one star particle. At L22 the equivalent
densities are 0.646, 41.3 and 646 per cubic centimetre. The separate
star formation threshold is 1 at these epochs. The parent and child
need not have equal densities. These conditions do not guarantee a
birth. The gas temperature, sampling and other local criteria matter.
The mass flag here does not describe the ΛCDM particle criterion.

## Elapsed time under explicit assumptions

We integrated the baryon plus Lambda clock from z = 99 with a cap
of 0.0425 in code time. The cap alone gives 621 intervals to z = 49
and 1809 to z = 0. From z = 3 onward the example assumes that cells on
the finest permitted level have wave speed 3 c_s + sum |v_i| of 100
or 200 km/s. It applies the hydro Courant limit with factor 0.4 across
the hierarchy. The calculation omits tighter acceleration limits and
changes in cost per step, solver iterations, queue delays and restarts.
It assumes no extra CFL constraint before z = 3. Each row uses its own
maximum level when computing the cooling restriction.

| Maximum | Ordinary cooling restriction | Steps for 100 / 200 km/s | Days at early cost |
|---|---|---:|---:|
| L14 | unchanged | 2617 / 3549 | 7 / 10 |
| L18 | on | 8489 / 15294 | 23 / 41 |
| L18 | off | 16605 / 31526 | 45 / 85 |
| L22 | on | 110562 / 219441 | 298 / 592 |
| L22 | off | 240417 / 479151 | 649 / 1293 |

These scenarios give neither bounds nor completion dates. Sparse dense
gas can leave the finest permitted levels empty. Gravity and feedback
can raise the cost. At L22 with ordinary cooling refinement the example
would need 12 to 23 s per step for a 30-day run. The low-redshift cost
has yet to be measured.

## Decision

Keep both L22 decks for startup only. Before long evolution, compare a
lower minimum birth level under ordinary cooling refinement with an
earlier release of dense cells. Test source resolution and conservation
through regridding and restart. In particular, lowering the birth level
alone can leave a fixed 70.8 comoving pc source narrower than its cell.
Measure the time step and cost with occupied fine cells before choosing
a production cap. Compare forces at common physical radii in both
models. See the [disc coverage estimate](../peak_disc_budget_1781455/).

The relevant sources at c457998a are init_time.kjhan.f90,
flag_utils.kjhan.f90, amr_parameters.jaehyun.f90, star_formation.kjhan.f90
and qumond_composite_runtime.f90 in patch/lagRamses, together with
hydro/courant_fine.f90. The original estimate used amr/units.f90 and
amr/constants.f90. The build uses patch/cuRamses/units.f90 and
patch/cuRamses/cooling_module.f90 for the density conversion.
