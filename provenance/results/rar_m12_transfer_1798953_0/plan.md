# An external test of the halo required by NGC 5105

[The synthetic comparison](outer_speed_2026-12-21.md) leaves a large
speed difference in the nominal disc and a nearly degenerate alternative
disc with a massive halo. We now ask if unscaled dark matter profiles
from hydrodynamic zooms yield similar accelerations. Do not use observed
velocities or adjust any simulated halo to improve the match.

Use the two single-host FIRE-2 Core systems within ±0.30 dex of the
nominal photometric stellar mass 1.62 × 10¹⁰ solar masses, m12r and m12z,
according to [Wetzel et al. Table 1](https://arxiv.org/pdf/2202.06969).
The discovery papers are Samuel et al. (2020) and Garrison-Kimmel
et al. (2019a), respectively. The aperture mass definitions differ.
Keep both for both disc cases and report the actual offsets.
The conditional sample does not test the frequency of massive
low-concentration haloes at fixed light.

1. At snapshot 600 check catalogue masses, centre, units, complete
   counts across chunks, at least one million high-resolution dark
   particles within R200m and the radius of the nearest low-resolution
   particle. Tabulate enclosed mass in 10 pc bins through 60 kpc.
   Use only radii below the first contaminant. Also bin the halo
   in cylindrical radius and absolute height relative to the short
   axis of the stellar second moment inside 10 kpc.
2. Add the spherical dark matter acceleration, without any donor
   baryons, to the Newtonian field in NGC 5105. Use the eight
   40–68 arcsec apertures, the same H I response and the 512³ field
   at 47.2 Mpc (M/L 0.5, gas factor 1) and 56.7 Mpc (0.7, 0.8).
   Report absolute and inner-normalized differences, the interval
   from discretizing enclosed mass, and the effect of halo flattening.
   Test the two endpoints together and the intervening samples without
   refitting. Compare the excess acceleration QUMOND requires with
   what the simulation supplies.
3. This transfer is a diagnostic. It discards the response of the
   original halo to replacing its baryons. The external simulations
   lack AGN feedback. They cannot replace the paired initial conditions
   or our own hydro runs.
