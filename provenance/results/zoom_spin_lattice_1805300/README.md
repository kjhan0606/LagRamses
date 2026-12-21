# Discrete test of the initial angular momentum from missing waves

We use the same fixed gas distributions and the same signed z = 99
baryon transfers as in the [continuum estimate](../zoom_spin_omitted_1805272/).
The velocity band spans 0.01 ≤ k < 2π/25 h/Mpc. We sample all allowed
waves in this band for each of six periodic box sizes. Each entry gives
the rms magnitude of the extra specific angular momentum over independent
Gaussian phases, in proper kpc km/s. The predicted mean vector is zero.

| Side (cMpc/h) | Q 434 | Q 451 | Q 470 | ΛCDM 434 | ΛCDM 451 | ΛCDM 470 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 50 | 0.173 | 0.248 | 0.459 | 4.933 | 5.137 | 12.712 |
| 100 | 0.155 | 0.189 | 0.401 | 5.727 | 5.744 | 14.693 |
| 200 | 0.334 | 0.368 | 0.854 | 5.919 | 5.845 | 15.159 |
| 400 | 0.363 | 0.387 | 0.924 | 5.964 | 5.877 | 15.272 |
| 800 | 0.401 | 0.397 | 1.014 | 5.971 | 5.882 | 15.290 |
| 1600 | 0.389 | 0.391 | 0.986 | 5.972 | 5.884 | 15.291 |
| Continuum | 0.393 | 0.394 | 0.995 | 5.972 | 5.884 | 15.292 |

The 1600 cMpc/h lattice gives rms values within 1% of the continuum
estimate for both models in all three regions. The 100 cMpc/h lattice
gives 39–49% of the continuum rms in Q and over 95% in ΛCDM. The
dependence on side length is nonmonotonic. For example, the normalized
cross moment in Group 434 changes from −0.852 at 50 to +0.516 at 100.
The signed transfers and discrete sampling both matter.

The existing zooms can test the dynamics of the prescribed realization.
For a test of volume sensitivity, compare paired changes in the long waves
at fixed short phases and fixed spatial resolution. Include the associated
density and velocity perturbations together. A single 100 cMpc/h control
does not settle convergence of this statistic. The 1600 cMpc/h lattice
is a numerical integration check and does not prescribe a simulation size.

## Method

We use k = 2πn/L. Each mode contributes velocity variance
(2π/L)³ p F² k^(ns−2) T_vb². The sum includes both signs of each
wavevector. At L = 50 cMpc/h the count is exactly 26. All six lattices
are subsets of the lattice for L = 1600 cMpc/h. We evaluate the phase
at each parent centre by a separable Fourier transform. We use the
gas centre of mass as the origin x = 0. Inside each parent, x = y + d,
where y is the parent centre and d the child offset, in comoving Mpc/h.

The response uses the cross product of the mass weighted mean of
x exp(i k·x) with the unit wavevector. We keep exp(i k·y) exactly
and expand only exp(i k·d) through first order. We measure the required
internal moments with all 4096 gas cells per parent. The norm of the
error before unit conversion is bounded by

    (k²/2) Σ_parents (|y| + max|d|) Σ_children m |d|² / M_total .

We check this bound for three individual wavevectors, evaluating
the complex exponential directly at every fine cell. The rms radius
must also match the [original measurement](../zoom_inner_spin_1805225/).
The [data](lattice.csv) include the integrated error bound for this
expansion, the ratio to the realized magnitude in the small box and
the normalized cross moment for common phases in the two models.
These checks address the calculation of the initial velocity moment.
They do not incorporate changes in density, selection, torques after
initialization or nonlinear dynamics in a larger volume.

Grammar job 1805294 stopped at the radius check because the Cartesian
trace had used a parent index. Job 1805300 at revision d0ecc98ff
sums over the parents first. It passed the unchanged radius test and
the direct phase checks, then completed in 25 seconds. No simulation
or new initial conditions were generated.
