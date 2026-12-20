# Why the gas in m11h slows down where the force predicts a rise

[Projected and intrinsic profiles (PDF)](results/rar_fire_support_1797911/m11h.pdf) ·
[Components by radius](results/rar_fire_gradient_1797864/rings.csv) ·
[Local gravity](results/rar_fire_localforce_1797881/slopes.csv)

![Outer gas motion in the FIRE-2 galaxy m11h](results/rar_fire_support_1797911/m11h.png)

The [slope comparison](fire_donor_slopes_2026-12-21.md) identified one
m11h view that passes a velocity regularity cut at 2 kpc resolution.
It has a declining rotation curve. Both gravity calculations predict
a rise. We examine this case after selection, with m11b and m11c
as controls. The inputs come from the [FIRE-2 Core release](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/m11h_res7100/)
and the previously extracted MHD+ aperture for m11c. Only the
original ΛCDM simulation evolved the gas. All measurements below
use a fixed 20 kpc source aperture. No observed rotation data enter.

## Projection

At inclination 60° and azimuth 90° the gas speed falls from 96.59
to 94.42 km/s over the six rings at 7.25–9.75 kpc. The total
midplane field predicts a rise from 102.00 to 109.13 km/s after
projection. We use the original neutral weights and cosine fit.
At the two ends the projected azimuthal motion falls short of the
circular prediction by 10.46 and 27.93 km/s. Radial motion adds
3.10 and 10.60 km/s to the fit, vertical motion 1.94 and 2.62 km/s.
The top right panel measures each term relative to the original
axisymmetric circular injection. The top left panel instead samples
the radial force at the gas positions.

We measure β by fitting log speed against log radius. With fixed
weights the projected velocities add linearly. For a circular speed L
and gas speed V in a ring we multiply every contribution to V − L
by ln(V/L)/(V − L), with limit 1/L. Fitting the same slope to each
term then recovers the difference in β exactly. This assignment uses
a straight path in velocity between the two curves. It separates the
kinematic terms without fitting an amplitude or assuming equilibrium.

| View and beam | Total β | Gas β | Azimuthal | Radial | Vertical |
|---|---:|---:|---:|---:|---:|
| 90°, no beam | 0.134 | −0.063 | −0.513 | 0.273 | 0.044 |
| 90°, 1 kpc | 0.159 | −0.093 | −0.589 | 0.286 | 0.052 |
| 90°, 2 kpc | 0.227 | −0.084 | −0.590 | 0.254 | 0.024 |
| 270°, 2 kpc | 0.243 | −0.066 | −0.479 | 0.184 | −0.015 |
| 90°, zero height and no beam | 0.051 | −0.263 | −0.448 | 0.140 | −0.006 |

The last row sets sky positions using zero height while holding
the velocities fixed. Only the third row passed the original selection.
With 50 pc pixels in place of 100 pc, that row gives −0.08355 for
the gas. Using [local axes](results/rar_fire_gradient_1797864/effects.csv)
from either the shape or the angular momentum of the gas in spherical
shells 0.5, 1 or 2 kpc wide changes the direction of the injected
velocity at fixed speed. All six resulting circular slopes stay
positive (0.250–0.273). We make no claim that these axes define
a unique warp.

Gas at true cylindrical radii below 7 kpc supplies 61% of the fit
denominator at 7.25 kpc. Nevertheless, replacing the velocities only
at true radii of 7–10 kpc by circular motion raises the gas slope to
+0.223. The [contributions](results/rar_fire_gradient_1797864/zones.csv)
to the original slope difference from inside, within and beyond this
interval are +0.019, −0.301 and −0.029.

## Local forces

We sample the three-dimensional Newtonian field of all matter and
the QUMOND solution for baryons at the same gas positions. We use
the [same static solver](fire_native_kinematics_2026-12-21.md) and
verify its full midplane profiles at 160 radii. We assign the
tangential speed √(−R g_R) where all four local forces point inward
(two models, in the plane and at the cell). This construction probes
radial force balance even in a potential that admits no circular orbit.
On the fine grid the shared cut removes at most 1.25 × 10⁻⁶ of the
fit denominator in the selected m11h rings.

| Predicted β at 2 kpc resolution | Total Newtonian | QUMOND |
|---|---:|---:|
| Mean midplane profile | 0.227 | 0.309 |
| Midplane at each gas azimuth | 0.221 | 0.268 |
| Local field at the gas position | 0.192 | 0.238 |

Using all three meshes (256³ and 512³ in 64 kpc, 384³ in 96 kpc)
gives 0.192–0.205 and 0.238–0.246 for the last row. Gas gives
−0.084. The [rms speed errors](results/rar_fire_localforce_1797881/errors.csv)
decrease to 9.19 and 15.88 km/s on the fine grid. The positive
slope persists for both fields. These tests vary the reconstruction
of a single simulation at fixed smoothing and particle resolution.

## Radial momentum of the gas

The lower panels use intrinsic velocities and all gas mass. We fix
the centre, systemic velocity and disc normal of snapshot 600.
Let W = F((R − r)/b) F(z/H), with F(x) = max(1 − x², 0)³.
The support lies inside the 20 kpc sphere for every window. We write
M = ∫ρ W d³x and use brackets for averages weighted by ρ W.
With positive outward R and signed radial acceleration g_R, define

    D = ⟨−R g_R⟩ − ⟨vφ⟩²
    K = Var(vφ) + ∫ρ [(W + R ∂R W) vR² + R ∂z W vR vz] d³x / M
    P = ∫p (2 W + R ∂R W) d³x / M
    T = −∂t ∫ρ W R vR d³x / M.

Multiplication of the conservative radial momentum equation by R W
and integration by parts give D = K + P + T in the absence of sources
or extra forces in an inertial frame. The azimuthal divergence integrates
to zero. The term in ∂z W includes transport across the vertical window.
The kinetic term includes coherent flow, not just random gas motion.
The [analytic check](tools/rar_fire_radbudget.py) uses a smooth
velocity field with nonzero radial and vertical fluxes. It recovers
the prescribed force balance to 10⁻⁸ (km/s)².

For pressure we adopt the ideal monatomic estimate p/ρ = 2u/3. The
[release description, section 4](https://arxiv.org/pdf/2202.06969)
gives the specific internal energy u in (km/s)². We matched every
one of the 492,325 gas cells in the aperture to its public position
and mass before reading u. This pressure estimate cannot reproduce
the exact hydrodynamic update. A separate neutral-weighted calculation
is a sensitivity check. Ionization and phase changes make that tracer
nonconservative.

At b = 1.5 kpc and H = 6 kpc, ⟨vφ⟩ falls from 89.51 to 77.00 km/s
as the force proxy rises from 100.12 to 105.56 km/s. The rms of D
across the six radii is 3,932 (km/s)². P has rms 282 (km/s)².
The [single-epoch residual](results/rar_fire_radbudget_1797897/budget.csv)
D − K − P goes from −5,207 to +8,670 (km/s)². Its rms is
4,804 (km/s)². Across b = 1, 1.5, 2 kpc, H = 3, 6, 10 kpc
and the three meshes, the [rms ratio](results/rar_fire_support_1797911/support.csv)
of this residual to D ranges from 0.98 to 1.49. The windows overlap.
These sensitivity tests are correlated.

## Measuring the time derivative

The public [output directory](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/m11h_res7100/output/)
and [time table](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/m11h_res7100/snapshot_times.txt)
provide snapshots 598 and 599 at 4.580588 and 2.289339 Myr before
snapshot 600. We follow the origin backwards with the final bulk
peculiar velocity, integrating 1/a by the trapezoid rule, keeping
the disc axes fixed. We use physical positions and peculiar velocities
relative to this common motion. Snapshot 600 reproduces the mass and
mean radial and azimuthal speeds used for the force budget.

We difference the integrated momentum and divide by the final
window mass. Differencing the mean velocity instead would lose
the change in gas mass and radial weights. We compare the two
backward differences with the endpoint derivative of a quadratic
through all three epochs. None of these estimates uses the
gravity residual to set its amplitude.

[Time derivative (PDF)](results/rar_fire_timeterm_1797958/history.pdf) ·
[By radius](results/rar_fire_timeterm_1797958/evolution.csv) ·
[By window and mesh](results/rar_fire_timeterm_1797958/rms.csv)

![The time term reproduces the change in sign of the residual](results/rar_fire_timeterm_1797958/history.png)

At b = 1.5 kpc and H = 6 kpc the estimated time term T has the
same sign as D − K − P in all six rings for all three estimates.
For the 2.29 Myr difference it rises from −5,414 to +8,593 (km/s)².
The original residual goes through zero between 8.25 and 8.75 kpc,
as do all three time estimates. On the 512³ grid we find the
following rms residuals across the six windows in (km/s)².

| Weight | Omit T | 2.29 Myr | 4.58 Myr | Three epochs, quadratic |
|---|---:|---:|---:|---:|
| All gas | 4,804 | 155 | 472 | 471 |
| Neutral proxy | 5,039 | 754 | 1,188 | 457 |

For all gas, the rms after including T is 3.1–12.7% of the
single-epoch value over all 27 combinations of grid and window for
the shorter interval. It is 5.1–33.5% for the wider interval and
8.5–19.0% for the quadratic derivative. These are ranges across
analysis choices. They provide no statistical error bars or evidence
that the shortest interval is the most accurate. All estimates
support a strong time dependence of the radial momentum in this
galaxy. The derivative and the pressure estimate refer to the
intrinsic fields. They cannot be read as fractional contributions
to the projected rotation slope.

The first comparison attempt (1797953) stopped before computing
a derivative because its row-count check allowed only one tracer.
1797958 verified all 324 combinations of epoch, tracer, radius,
radial width and height before differencing the original tables.

## Interpretation and reproducibility

The time term tests the radial balance of the simulated gas in its own
gravitational field. It does not turn three-dimensional gas momenta into
a correction measurable from a single velocity map. In particular the
logarithmic slope in the projected rings and the force budget in the
three-dimensional windows are different quantities. We have used
peculiar velocities in physical windows, neglected expansion terms and
forces outside the aperture, adopted a constant reference motion, and
omitted explicit momentum injection and mass exchange. The softened
static field differs from the native force solver. Differencing over
finite intervals adds a timing uncertainty. These effects can contribute
to the remaining mismatch.

For the matched zooms, accumulate mass and radial momentum in fixed
windows and output the force, pressure, transport and feedback integrals
at successive steps. These small tables can distinguish a persistent
force residual from rapidly changing gas flow without storing a sequence
of full snapshots. Apply this test independently in both gravity models
before using the projected slope as a discriminator.

| Grammar job | Measurement |
|---|---|
| [1797864](results/rar_fire_gradient_1797864/) | Projection, tilt, source radii and velocity components |
| [1797881](results/rar_fire_localforce_1797881/) | Local Newtonian and QUMOND fields |
| [1797885](results/rar_fire_energy_1797885/) | Internal energy, archive identifiers and checksum |
| [1797897](results/rar_fire_radbudget_1797897/) | Momentum terms and analytic check |
| [1797911](results/rar_fire_support_1797911/) | Spatial sensitivity and profiles |
| [1797916](results/rar_fire_moments_1797916/) | Moments from the three epochs |
| [1797958](results/rar_fire_timeterm_1797958/) | Time derivatives and residuals |

Each result folder includes the submitted script, task source, revision
and hashes. Large apertures and energy arrays remain on GPFS. The range
ledgers identify the public source bytes. The new jobs wrote no simulation
snapshots or backups.
