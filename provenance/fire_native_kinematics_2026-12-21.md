# Rotation and radial acceleration in the native FIRE-2 galaxies

## What the simulation supplies

We use the [FIRE-2 Core release](https://flathub.flatironinstitute.org/fire)
for m11i and m11e at snapshot 600 (redshift zero). Both supplied
dark profiles in the [J124531 experiment](wallaby_five_profile_haloes_2026-12-21.md).
Here each galaxy supplies its own stars, gas, dark matter and velocities.
We ask two questions. How well does the gas trace the radial force?
How much does that force change if we instead solve QUMOND for the
same three-dimensional baryons?

[Grammar 1796999](results/rar_fire_native_1796999/) checked file identity
against the original remote archive records and read only the required
byte ranges. We used the tracked centres and peculiar velocities and the
[snapshot conventions of Wetzel et al. (2023), sections 4.2 and 4.7](https://arxiv.org/pdf/2202.06969).
We divided coordinates by h, applied periodic offsets and multiplied by
the scale factor. Velocities include the square root of the scale factor.
For each species we verified the mass inside every 10 pc grid point to
20 kpc against the [previous census](fire_wallaby_2026-12-20.md).
Neither aperture includes coarse dark particles. The mean stellar
velocity within 8 kpc agrees with the tracked velocity to better
than 0.003 km/s in both systems.

| Host | Gas cells | Stars | Dark particles | Stellar mass (10⁹ M☉) | Gas mass (10⁹ M☉) |
|---|---:|---:|---:|---:|---:|
| [m11i](results/rar_fire_native_1796999/m11i_summary.json) | 200583 | 191543 | 467022 | 1.021 | 1.615 |
| [m11e](results/rar_fire_native_1796999/m11e_summary.json) | 272647 | 288576 | 813767 | 1.526 | 2.171 |

We weight gas motion by cell mass times the neutral fraction of
hydrogen. This proxy assumes a common hydrogen mass fraction. It
does not separate molecular gas or include radiative transfer.
All gas and stars contribute to the baryonic force. The axis follows
the angular momentum of the weighted gas within 10 kpc. We measure
azimuthal and radial velocities within 1 kpc of that plane in rings
0.5 kpc wide. We measure dispersion directly from the distribution
of cell velocities. Thermal broadening is absent. These intrinsic
quantities require no circular-orbit or pressure correction.

## Force calculation

We assign mass to the eight neighbouring cells by trilinear weights
and remove the spatial mean in the periodic Poisson solve. We apply
an isotropic Gaussian of standard deviation 250 pc to the input
density in Fourier space for the main comparison. This sets a common
physical smoothing scale. We also test zero additional smoothing
at 250 pc grid spacing. The full cube makes no reflection or
axisymmetry assumption. The second Poisson solve adds the source
−∇·[(ν−1)g_N] to the baryonic Poisson equation, with
ν = (1 + √(1 + 4a₀/|g_N|))/2 and a₀ = 1.2 × 10⁻¹⁰ m/s².
We separately solve for the Newtonian field of the dark particles.
The latter plus the Newtonian baryonic field defines the total
field for the FIRE mass distribution.

[Grammar 1797011](results/rar_fire_fieldcheck_1797011/spherical.csv)
checked rotation signs on a tilted ring. On a random 32³ density
field the full force vectors agreed with the [independent implementation](tools/analyze_qumond_spherical_reference.py)
to a relative norm difference below 2 × 10⁻¹⁵ for both laws. For a
central mass of 10⁹ M☉ on a 256³ grid the mean radial accelerations
agreed with the isolated point mass predictions within 0.37 per cent
at 2, 3, 4 and 6 kpc. This includes finite-volume and smoothing effects.
The test checks the post-processing implementation. It says nothing
about the accuracy of a cosmological adaptive mesh.

## Comparing the fields to gas rotation

[Grammar 1797021](results/rar_fire_nativefield_1797021/rings.csv) sampled
256 azimuths in each midplane ring. We report the square root of radius
times mean inward acceleration as a circular speed proxy. A nonaxisymmetric
potential need not admit circular orbits. We also tabulate forces sampled
at gas positions. These have different vertical and azimuthal weights.

[Grammar 1797026](results/rar_fire_nativerar_1797026/selection.csv) required
positive mean inward accelerations and changes below 5 per cent for
all three fields in both tests. The first halves the spacing from
250 to 125 pc in a 64 kpc cube. The second enlarges the cube from
64 to 96 kpc at 250 pc spacing. All 20 rings in both galaxies met
these numerical criteria. A 128³ grid provides a coarser check.
These comparisons vary the reconstruction of the same particles.
They cannot establish convergence with hydrodynamic mass resolution,
the effect of mass beyond 20 kpc or the accuracy of an isolated
boundary condition.

For the logarithmic acceleration comparison we used prograde means
and at least 100 effective tracers, defined by the squared sum of
weights divided by the sum of squared weights. This latter criterion
limits concentration of the weights. It cannot ensure independent
gas motions. The grey areas show every excluded bin. In m11e the
first ring has an effective count near one. The next five rotate
in the opposite sense relative to the adopted axis. In m11i the
last ring falls below the count threshold. The different radial
ranges prevent a direct comparison of the two samples as a population.

![Gas streaming and circular speeds](results/rar_fire_nativerar_1797026/rotation.png)

[Figure PDF](results/rar_fire_nativerar_1797026/rotation.pdf) and
[summary including sensitivity tests](results/rar_fire_nativerar_1797026/summary.csv).
The black points give signed mean gas streaming. The curves show
the Newtonian fields of all matter and of baryons alone, and the
QUMOND prediction for those same baryons. Each included ring has
equal weight below. Velocities and their differences are in km/s.

| Host | Ring centres (kpc) | Rings | Median gas minus total | Median QUMOND minus total | RMS gas minus total | RMS gas minus QUMOND | RMS radial flow |
|---|---|---:|---:|---:|---:|---:|---:|
| m11i | 0.75–9.75 | 19 | −19.72 | +16.75 | 19.94 | 35.62 | 11.28 |
| m11e | 3.75–10.25 | 14 | −46.60 | −2.93 | 49.71 | 46.86 | 30.47 |

The median log ratio of squared gas speed divided by radius to
the total Newtonian acceleration is −0.348 dex in m11i and −0.701
dex in m11e. Relative to QUMOND it is −0.575 and −0.667 dex. The
median QUMOND to total acceleration ratios in log units are +0.230
and −0.032 dex. Tightening the force cuts to 2 per cent leaves
18 and 12 rings with corresponding offsets of +0.225 and −0.035 dex.
Testing sensitivity to the Gaussian filter removes two inner rings
in m11i. In both systems the discrepancy between mean gas rotation
and the reconstructed total circular speed exceeds the RMS separation
between the two gravity predictions (15.92 and 3.09 km/s).

## Projected velocity experiment

[Grammar 1797034](results/rar_fire_nativeview_1797034/stats.csv) used
eight viewing azimuths at 45° intervals and inclination 60° relative
to the same 10 kpc axis. We projected all gas in the sphere, including
gas above the slab used for the intrinsic measurement. For each view
we gridded the neutral-weight proxy and its product with the line of
sight velocity. We convolved both with the same Gaussian beam and
fitted the coefficient of sin(i) cos(θ) in each projected ellipse
by intensity-weighted least squares. We fixed the systemic velocity,
centre, inclination and position angle to their input values. There
is no measurement noise. We repeated the fit with only the true
azimuthal component of each cell velocity. The difference measures
the contribution of radial and vertical velocities to the fit for
this viewing geometry.

The table shows median RMS discrepancies in km/s at a beam FWHM of
1 kpc. We use the same included rings for every viewing angle of a
given galaxy. Medians run over [views of one system](results/rar_fire_nativeview_1797034/sightlines.csv).
These are not independent galaxy samples. Changing the sky pixel
size from 100 to 50 pc changed the fitted velocities by 0.06 km/s
RMS in m11i and 0.20 km/s in m11e.

| Host | Fit vs total | Fit vs QUMOND | Fit vs intrinsic gas | Full vs azimuthal velocities only |
|---|---:|---:|---:|---:|
| m11i | 19.13 | 34.79 | 5.17 | 3.07 |
| m11e | 50.90 | 48.35 | 26.93 | 26.62 |

The total field lies closer to the fitted velocities in all eight
m11i views. QUMOND lies closer in all eight m11e views. These orderings
also hold with zero and 2 kpc beam widths. Both galaxies evolved in
ΛCDM. Thus the smaller RMS can point to the alternative force even
when we know the simulation used standard gravity.

The [angular momentum vectors](results/rar_fire_nativeview_1797034/axes.csv)
help explain why m11e is a poor circular tracer. Inside 5 kpc its gas
axis differs from the 10 kpc axis by 80°. The magnitude of the vector
sum is only 14 per cent of the sum of the magnitudes. Cancellation
makes the inner direction uncertain. We therefore cannot infer a
coherent 80° warp. At 1 kpc beam width the contribution of noncircular
velocities to the fitted speed greatly exceeds the 3.09 km/s RMS
separation of the two circular curves. Removing those velocity
components still leaves large discrepancies. Projection alone cannot
explain why the intrinsic azimuthal streaming is slow.

These are external ΛCDM examples with two deliberately selected hosts.
The Core simulations do not include AGN feedback. We have neither
evolved these galaxies in QUMOND nor measured an observed rotation
curve. Future comparisons should separate the force relation from
the relation inferred using streaming velocities, and test selection
for regular rotation using observables before looking at the gravity
ranking. Cross-checks on a larger sample and matched initial phases
in the project zooms remain necessary.
