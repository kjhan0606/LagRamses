# How the H I beam changes the predicted velocities of J124433−021916

We used the [two FIRE-2 haloes](../../fire_wallaby_2026-12-20.md)
that match the stellar mass to within 0.3 dex at the median distance
for the constant SFR prior. We also used the previous NFW draws.
We did not select haloes by their rotation curves. Both halo models
use Newtonian baryonic forces from the same maps as QUMOND. No
measured H I velocities enter this calculation.

## Calculation

We reconstructed the H I profile from the integrated emission with
the previous smoothing strength of 5. The gravity calculation samples
320 radii out to five beam widths. Both meshes span 32 beam widths.
The cell sizes are 1/8 and 1/16 of the beam. We checked both forces
against the archived solutions at all three offsets on both meshes.
The baseline circular speed differences must also reproduce the
prior medians. Sampling the force at small intervals does not add
spatial information to the maps.

For a thin axisymmetric H I disc we evaluated the sky velocity at
positive major-axis offsets of 0.5, 1.5 and 2.5 beam widths. The
positive axis denotes the receding side by convention. We formed
the first moment by integrating B Σ_HI v_rot sin(i) cos(θ) over
the disc and dividing by the integral of B Σ_HI. The area element
is R dR dθ. B is an elliptical Gaussian with FWHM 30.127 by 30.027
arcsec and position angle 1.99 degrees. The optical r band gives
i = 62.35 degrees and PA = 88.20 degrees. The g and z variants
change only the projection and follow each new major axis. They
do not refit the density. We verified unit flux response and
opposite velocities on the two sides. The reference quadrature
uses 32 radial intervals per beam and 256 angles.

The pressure tests add σ² d ln Σ_HI / d ln R to both squared
circular speeds for a constant dispersion of 8 or 12 km/s. These
are illustrative values. We use the local slope of the tapered
H I profile, which can exaggerate the correction in the outskirts.
We omit a radius for both models if either squared speed is
nonpositive or if the simulation does not cover that radius.
We require 99% common flux coverage at each of the three offsets
and normalize the moments over that common support.

In [beam.csv](beam.csv), ring 0 denotes the second difference
v₁ − 2v₂ + v₃. It cancels a linear trend across the three offsets.
All speeds are in km/s. The columns circular and projected always
refer to pressure-free pairs before the beam. The columns q and
halo_los give the individual convolved velocities. We evaluate diff
for each paired draw before taking quantiles. The aperture sample
uses the common distance draws with all three centres within 20 kpc.
The mass_window selection further imposes the stellar mass cut for
each FIRE host separately. [checks.csv](checks.csv) reports flux
coverage and the weight beyond the measured stellar and gas radii.
[profile.csv](profile.csv) gives accelerations in m/s² and H I
surface density in solar masses per square parsec.

## Results from Grammar 1795303

![Before and after beam convolution](beam.png)

The figure uses the finer force mesh, the constant SFR prior and
4096 distance draws with no pressure correction. Each pair of
markers shares an offset. Horizontal shifts separate the symbols.
Bars show the 16th and 84th percentiles across draws. They do not
include observational velocity errors.

| Halo | Before beam at 1.5 FWHM | After beam at 1.5 FWHM | After beam, 16th to 84th percentile |
| --- | ---: | ---: | ---: |
| m11i | +5.40 | +6.72 | +5.61 to +8.05 |
| m11e | −12.37 | −7.93 | −9.51 to −5.98 |
| NFW | −3.91 | −1.12 | −6.24 to +3.61 |

All entries are QUMOND minus the halo prediction in km/s along
the line of sight. The FIRE hosts bracket QUMOND in every draw
at this offset. Applying the mass window separately gives +6.79
and −7.17 km/s (3868 and 2807 draws). Halving both quadrature
resolutions changes the three aperture medians by less than
0.004 km/s. The coarser force mesh gives +6.56, −8.09 and −1.28
km/s. Both optical alternatives and both pressure tests preserve
the opposite signs. The other stellar prior also preserves the
signs, but neither host then satisfies the stellar mass window at
the median distance.

The inner offset is especially sensitive to the beam. For m11i
the median changes from −2.20 to +1.06 km/s. For NFW the median
second difference in the velocity contrast changes from +0.43 to
+6.39 km/s. A measured second difference would therefore need a
forward model of the beam even if the intrinsic curves were nearly
parallel over these three points. At 2.5 beam widths, 11.9% of
the flux weight comes from beyond the last measured stellar annulus,
compared with only 0.29% at 1.5 beam widths.

These are idealized predictions at points on the major axis.
The model omits pixel integration, finite spectral masks, noise,
warps and noncircular streaming. The two fixed dark matter profiles
do not sample the full cosmological distribution at fixed stellar
mass. A single speed at 1.5 beam widths cannot determine which
gravity model is preferred without independent halo constraints.
A comparison of local structure needs more resolved radii.
