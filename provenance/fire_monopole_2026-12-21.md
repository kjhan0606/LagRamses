# Can exterior gravity distinguish the rotation curves?

A different spherical halo for each of eight FIRE-2 galaxies can match
the QUMOND circular speeds at six radii to within **0.40 km/s**, even
when we constrain the total mean radial acceleration to ±0.02 dex on
spheres at 12, 16 and 18 kpc. Each galaxy uses a single nonincreasing
density profile across all three meshes. Matching the original
Newtonian fields with their simulated haloes to the same exterior
tolerance requires up to 0.48 km/s. The two sets of fits are separate.

This is a constructive counterexample to using the six circular speeds
and the three exterior accelerations alone as a general discriminator.
It leaves open how often ΛCDM galaxy formation produces the required
profiles at fixed baryon distribution. The cutouts, field solver and
numerical limits are specific to this exercise. No observed velocities
or new cosmological snapshots entered the analysis.

## A test with no galaxy rotation in the normalization

[Grammar 1799825](tools/rar_fire_monopredict.py) fixed each halo amplitude
with just one spherical mean of the total radial acceleration. At radius
s the multiplier equals (g_target(s) − g_bar(s)) / g_dark,donor(s).
QUMOND supplies its own g_target. In the native and simulated motion
controls, g_target comes from the original Newtonian field. Each
normalization is specific to the target model. We use no inferred dark
mass as a common datum. A sphere average is an ideal dynamical constraint
that would require its own tracer model in an observation.

For each of the seven alternative haloes, we then predicted the six
beam-convolved gas speeds and two [stellar moments](fire_stellar_split_2026-12-21.md)
split by metallicity. We took the median prediction separately for each
speed and recorded the largest absolute error among the eight. This
median is a forecast across the sample and need not correspond to a
single halo. The table gives km/s for the 12 kpc constraint.

| Galaxy and beam | Static QUMOND | Native gravity | Simulated motions |
|---|---:|---:|---:|
| m11b, 1 kpc | 6.09 | 4.96 | 5.62 |
| m11b, 2 kpc | 5.77 | 4.96 | 5.62 |
| m11c, 2 kpc | 1.33 | 1.78 | 12.82 |
| m11h, 2 kpc | 1.75 | 0.48 | 14.47 |

For m11b we quote the median over eight azimuths. The other galaxies
each contribute one azimuth. These 18 combinations of azimuth and beam
cover only three galaxies. The first two columns assume circular gas
motion and equilibrium stellar moments. The last uses velocities from
the original FIRE-2 simulation. In m11c and m11h the difference between
the last two columns is large despite the identical halo normalization.
Interpreting a speed discrepancy as a gravity signal requires a reliable
kinematic model.

![Maximum discrepancies in each view after fixing the exterior force](results/rar_fire_monopredict_1799825/forecast.png)

[PDF](results/rar_fire_monopredict_1799825/forecast.pdf) ·
[Per halo](results/rar_fire_monopredict_1799825/forecasts.csv) ·
[Per view](results/rar_fire_monopredict_1799825/views.csv) ·
[Grid and box sensitivity](results/rar_fire_monopredict_1799825/report.csv)

## When does the choice of halo matter?

The [plan](fire_monopole_plan_2026-12-21.md) also asks if any halo in the
set can match the intrinsic circular speeds. The six radii run from
7.25 to 9.75 kpc at 0.5 kpc intervals. At fixed baryonic gravity, squared
speeds and exterior accelerations are linear in the halo amplitudes.
[Grammar 1799824](tools/rar_fire_monolimit.py) first used one donor,
then allowed nonnegative combinations of all seven with the same
coefficients at every radius. It intersected speed intervals and
minimized the required maximum logarithmic error in exterior gravity.
It used linear programming for the mixtures and a bisection tolerance
of 10⁻⁶ dex for the joint exterior constraint.

At 2 km/s with ±0.02 dex allowed at all three exterior radii, halo
mixtures can match seven of eight QUMOND profiles and six of eight
native controls on the fine grid. In m11d both fail. With stellar
moments included, all ten eligible sightlines can match QUMOND,
but the eight m11b sightlines fail the native control even before
applying the exterior constraints. This failure exposes the limited
range of the halo sample. Combining different galaxies does not
guarantee a dynamically realizable halo.

At 1 km/s and ±0.02 dex the native control succeeds while the QUMOND
match fails in m11v on all three meshes. Its minimum width is
0.0249–0.0271 dex for QUMOND and below 0.0001 dex for the native
field. No m11v view passed the [gas regularity test](results/rar_fire_donorgas_1797763/rates.csv).
The independent spherical profiles below test whether the failure
survives a change in halo family.

[All fits and coefficients](results/rar_fire_monolimit_1799824/limits.csv) ·
[Counts and stability](results/rar_fire_monolimit_1799824/census.csv)

## One spherical profile across all meshes

[Grammar 1799834](tools/rar_fire_monoshape.py) tested the apparent
separation in m11v against a wider family. For a spherical effective
halo, each inner speed interval implies bounds on G M(<r) through
r (v² − v_bar²). At exterior radii the bounds are r² (g − g_bar).
A nonnegative, nonincreasing density makes the enclosed mass an
increasing concave function of r³. We constructed the smallest such
curve above the lower bounds and checked the upper bounds. A linear
program in shell densities independently verified feasibility around
the optimum. The [per-mesh solutions](results/rar_fire_monoshape_1799834/flexible.csv)
on the finest mesh reproduce the three exterior accelerations exactly
with maximum QUMOND speed errors of 0.0775 km/s for m11b, 0.3532 km/s
for m11v and zero within numerical precision in the other six systems.
The m11v residual falls to zero if density can rise outwards.

[Grammar 1799841](tools/rar_fire_monostable.py) then intersected the
bounds from the 512³ and 256³ grids in a 64 kpc box and the 384³ grid
in a 96 kpc box before fitting. For QUMOND the largest required speed
error becomes 0.3974 km/s in m11v. It is 0.4769 km/s in m11d for
the native control. These values are unchanged for allowable exterior
errors of 0.02, 0.05 and 0.10 dex. At 1 km/s the minimum common
exterior tolerance ranges from 0.0061 to 0.0076 dex for QUMOND, and
0.0131 to 0.0166 dex for the native field. Much of this tolerance
reflects changes between numerical boxes. It does not measure an
observational precision requirement.

![Uniform error bounds for a single profile across meshes](results/rar_fire_monostable_1799841/stable.png)

[PDF](results/rar_fire_monostable_1799841/stable.pdf) ·
[Error bounds](results/rar_fire_monostable_1799841/stable.csv) ·
[Explicit profiles, G M in kpc (km/s)²](results/rar_fire_monostable_1799841/profiles.csv)

The spherical model describes the effective force through the sampled
radii. The construction guarantees nonnegative shell densities but
does not supply a distribution function, a stable cosmological history
or a prediction for the stellar velocities. It uses spherical Newtonian
gravity for the extra component and the original three-dimensional
field for the baryons. The 20 kpc source cut and periodic mean affect
the targets. A separate set of paired hydrodynamic simulations must
measure the conditional range of halo profiles. The [early gas
comparison](peak_r2_response_2026-12-21.md) still precedes galaxy formation.

## Field checks and execution

[Grammar 1799795](tools/rar_fire_monofield.py) repeated the static
solves and checked the archived rotation curves. Array member 6
stopped on a mass sum in m11q. Pairwise summation in 1799814 recovered
agreement at the original relative tolerance of 10⁻¹⁰. The dependent
job 1799812 was cancelled. Jobs 1799816 and 1799818 failed to import
the local analysis module. The corrected jobs 1799824 and 1799825
used the same verified inputs.

The angular quadrature used 192 Gauss–Legendre nodes and 384 azimuths.
Halving both counts changed each acceleration by less than 0.0011%.
After subtracting the periodic mean density, Newtonian flux agreed
with particle masses to 0.124% or better despite 0.25 kpc smoothing.
QUMOND excess flux agreed with the integrated source vector to within
0.018%. These [checks](results/rar_fire_monolimit_1799824/accuracy.csv)
assess the fixed periodic solutions. They cannot establish accuracy
in isolated space or across AMR boundaries.
