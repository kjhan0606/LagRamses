# Different radial accelerations at the same baryonic force in FIRE-2 m11b

## The controlled experiment

The [previous shape test](fire_outer_geometry_2026-12-21.md) preserved
the spherical mass profile. The Newtonian radial field changed when we
redistributed the baryons over a sphere. We now preserve the total
baryonic mass and the azimuthal mean of the inward Newtonian force at
eight radii in the original disc plane. We vary the three-dimensional
mass distribution and recompute the full QUMOND field.

We use spherical shells with nonnegative masses. The centre extends
to 6 kpc, followed by shells of width 0.25 kpc to 11.5 kpc and a final
shell to the mass aperture. Each shell has constant density before the
common 0.25 kpc Gaussian smoothing. The initial enclosed mass at radius r
is r² g_bar(r)/G plus the uniform mass subtracted in the periodic box.
For the fit, we transpose the force interpolation and the angular average
on each ring, then apply the self-adjoint Poisson solver to obtain the
force per unit shell mass. We minimize the sum of squared fractional
changes in shell mass, subject to the total mass and the eight force
constraints. Only Newtonian forces set the shell masses.

We mix the resulting spherical density with the original stellar and gas
density in proportions 0, 0.25, 0.5, 0.75 and 1 of the original disc.
These are mathematical controls. The parameter is a mixture weight,
not an inferred disc fraction. The total mass and eight forces are
linear in density. We solve QUMOND separately for each mixture.

| Grammar job | Aperture (kpc) | Box (kpc) | Cells per side | Cell width (pc) |
|---|---:|---:|---:|---:|
| [1797216](results/rar_fire_equalforce_1797216/) | 20 | 96 | 384 | 250 |
| [1797217](results/rar_fire_equalforce_1797217/) | 20 | 64 | 512 | 125 |
| [1797218](results/rar_fire_equalforce_1797218/) | 50 | 128 | 512 | 250 |

All fitted shell masses are positive. Direct forward evaluation gives
a maximum relative mismatch of 1.8 × 10⁻¹⁴ at 7.25, 7.75, …, 10.75 kpc.
At the intervening samples every 125 pc, the largest mismatch is 0.022%
or less ([checks](results/rar_fire_equality_1797237/checks.csv)).
This measures the accuracy of the matching procedure on each mesh.
It places no comparable bound on the accuracy of the gravitational field.

![Radial and acceleration coordinates for five mass distributions](results/rar_fire_equality_1797237/equalforce.png)

[Figure PDF](results/rar_fire_equality_1797237/equalforce.pdf). The left
panel shows the radial profiles on the finest uniform grid. The right
panel follows the same curves in acceleration space. The four dots on
each line correspond to 7.75, 8.25, 9.75 and 10.25 kpc. The vertical arrow uses the two radii on the disc curve with the same
baryonic acceleration. All accelerations here are intrinsic mean radial
forces before projection.

## Two radii on the same disc

[Grammar 1797229](results/rar_fire_roots_1797229/roots.csv) solved
g_bar(a) = g_bar(10.25 kpc) on the interval 7.75–9.00 kpc separately for
each density. We evaluated the field by interpolation from the mesh.
We found one bracket in the sampled interval in every case. The code
found the radii before solving the second Poisson equation. The test
uses the outermost original ring and an interval chosen after inspecting
the profile. It is exploratory.

[Grammar 1797237](results/rar_fire_equality_1797237/locations.csv) gives
the fractional change 100 × [g_Q(10.25)/g_Q(a) − 1] with 2,048 angular
samples. The inner radii in the table refer to the original disc.

| Box (kpc) | Inner radius (kpc) | g_bar (10⁻¹³ m s⁻²) | Disc change | Sphere change |
|---|---:|---:|---:|---:|
| 96 | 8.1810 | 8.4010 | +7.604% | +0.0178% |
| 64 | 8.2557 | 8.2810 | +7.402% | +0.0731% |
| 128 | 8.1890 | 8.3916 | +7.516% | +0.0076% |

The 256, 512 and 2,048 direction estimates differ by less than 0.00018
kpc in radius and 0.000005 dex in the log acceleration ratio. The root
shifts by about 0.075 kpc across meshes. The separation in the 64 kpc
box is 1.9943 kpc. It falls below the 2 kpc threshold in the previous
pair selection and does not count as another qualifying pair.
The small departures from zero for the sphere include discretization
and periodic boundary effects.

At the original 7.75 and 10.25 kpc centres, the Newtonian difference
in log acceleration is −0.01409 dex on the fine grid for every mixture.
The [QUMOND difference](results/rar_fire_equality_1797237/contrasts.csv)
runs from −0.00695 through −0.00036, +0.00930 and +0.02034 to +0.03163
dex with increasing disc weight. Matching the local mean baryonic field
therefore does not fix the QUMOND slope. The construction changes the
radial mass profile as well as the angular distribution. It does not
identify a unique change in thickness, shape or individual gas rings.

## Check with the compiled lagRamses operator

We used the [existing static test driver](tools/ddo52_native.f90) and
the compiled composite solver from build 1775113 (a8b242a9). We checked
the driver, executable and input hashes against the archived build.
The driver accepts two arbitrary density maps. We supplied the spherical
control and original m11b disc from the 64 kpc box at the two endpoints
of the mixture. Neither run read DDO 52 data. We applied the same Gaussian
filter to the same 512³ source maps, averaged the density into AMR leaves
and checked total mass conservation. The operator used zero external field.
The static test has no time integration, hydrodynamics or snapshot output.

[Grammar 1797260](results/rar_fire_composite_1797260/) used 632,920
leaves with 250 pc cells across the sampled annulus. [Grammar 1797261](results/rar_fire_composite_1797261/)
refined the annulus to 125 pc with 810,482 leaves in total. Every
interpolation stencil in the measurement lay on the finest local level.
Both meshes used the same axis and 256 azimuths. All eight Newtonian
and QUMOND solves reached a relative residual below 10⁻⁹.
[Grammar 1797281](results/rar_fire_amrcompare_1797281/contrast.csv)
checked solver status and the three original outer pairs. The numbers
below are log₁₀(g_outer/g_inner) for the original disc.

| Radii (kpc) | Uniform 125 pc | AMR 250 pc | AMR 125 pc |
|---|---:|---:|---:|
| 7.75–9.75 | +0.02262 | +0.02309 | +0.02286 |
| 7.75–10.25 | +0.03163 | +0.03212 | +0.03189 |
| 8.25–10.25 | +0.03106 | +0.03145 | +0.03121 |

The maximum absolute fractional difference in the [disc QUMOND field](results/rar_fire_amrcompare_1797281/stats.csv)
relative to the uniform solution over 7.5–10.5 kpc falls from 0.367%
to 0.131%. On the two AMR meshes, the original and spherical Newtonian
fields differ by at most 0.381% and 0.113%, respectively, at the four
[original ring radii](results/rar_fire_amrcompare_1797281/matching.csv).
The spherical fit was performed on the uniform mesh only. We have
checked the sign and magnitude at fixed radii in the compiled solver.
The continuous equal-acceleration root search above uses the uniform
operator. These local checks do not establish force accuracy at moving
coarse–fine boundaries in a cosmological run.

## Scope of the result

The mean radial baryonic acceleration alone cannot describe these
two branches of the m11b QUMOND solution. A single-valued local
prescription must predict identical accelerations at an exact crossing.
The same statement need not hold for the full vector field, the force
away from the midplane or the surrounding mass distribution. The
comparison addresses a mechanism within QUMOND. It cannot by itself
distinguish QUMOND from ΛCDM using observed rotation speeds.

The [prospective m11q test](fire_m11q_kinematics_plan_2026-12-21.md)
supplies an important limitation. We checked the manifests and summary
of Grammar 1797205 from 97b301c6 after 1797183 completed. All twenty
rings passed the force and particle cuts, but zero pairs met the fixed
baryonic match and distance criteria. No sightline passed the regularity
test at either 1 or 2 kpc. This galaxy provides no independent test
of the sign reversal. Its output directory is
`/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_fireqfield_1797205`.
The selection remains unchanged. The observational velocity targets
remain blind, and a comparison of self-consistent hydrodynamical
evolution in the two cosmologies is still required.
