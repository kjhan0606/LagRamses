# Can one spherical halo reproduce both DDO 133 force and bends?

Grammar job 1754586 ran [revision c5e2dee](https://github.com/kjhan0606/LagRamses/tree/c5e2dee7820bc7783f214f0042566e4e67d0439f).
The test uses [nine mass deprojections](../ddo133_remap_1754481/README.md)
and reproduces the [earlier 5 by 5 grid](../ddo133_maprar_1754558/README.md)
before refinement. The target consists of the azimuthally averaged
inward QUMOND forces. No observed velocities enter.

## Restricted halo families

For each orientation and family, F is the largest absolute discrepancy
in log10 acceleration at radii beyond 1 kpc. B is the largest absolute
difference of signed bends over the 20 broad triplets. Both are in dex.
The [choices](products/choices.csv) include the separate minima F_min
and B_min and an illustrative compromise minimizing

    max(F / F_min, B / B_min).

A value of one attains both optima. These scales reflect the sampled
model family and do not measure experimental uncertainty. The two
summaries come from the same radial forces, so they cannot count as
independent evidence. The [frontier](products/frontier.csv) retains
the nondominated 81 by 81 assignments to allow other tradeoffs. The
offset ranges remain ±0.15 dex for stellar mass at fixed halo mass
and ±0.11 dex for concentration.

## Inverse test without a prescribed radial profile

For each of the 15 rings, the spherical mass required inside radius r
is M(r) = r² [g_Q(r) − g_bar(r)] / G. This follows directly from
Newtonian spherical symmetry. The [shell table](products/shells.csv)
lists enclosed mass in solar masses and the finite difference of mass
divided by shell volume in solar masses per cubic kpc, starting with
zero enclosed mass at the origin. Nonnegative shell densities suffice
to realize the sampled radial accelerations with a piecewise constant
spherical density. Any increase in successive shell mean densities
rules out an exactly matching nonincreasing density on those knots.

The [summary](products/summary.csv) checks the reconstructed total
force and bends and reports the discrepancies at 189 intermediate
radii from 66 to 165 arcsec, spaced by 0.5 arcsec excluding the
original knots. The intermediate radii sample the same interpolated
force maps and are correlated. The fine shell differences test the
sign of mass increments when using every sample within that band.
Subcell derivatives are sensitive to interpolation and field resolution.
The construction does not reproduce the full angular force, establish
a stable phase space distribution or predict a cosmological halo.

## Results

Across all nine views, the compromise ratio on the 81 by 81 grid
spans 1.050–1.061 for NFW and 1.558–1.610 for DC14. At the
reference orientation NFW reaches F = 0.0964 and B = 0.0549 dex.
DC14 reaches F = 0.2344 and B = 0.0507 dex. The relative compromise
is modest for NFW even though its absolute errors remain nonzero.

All reconstructed shell densities are positive. At every orientation
the reconstructed radial acceleration and broad bends agree at
the original knots to within 4e-15 dex. The largest absolute
discrepancy between knots ranges from 0.00227 to 0.00256 dex.
The 0.5 arcsec sampling has zero negative increments in the tested
band. However, the original 15 shells have two or three outward
increases in mean density in every orientation. At the reference
orientation the density rises from 1.18e7 solar masses per cubic
kpc in the shell ending at 88 arcsec to 1.52e7 in the shell ending
at 121 arcsec. The finite NFW and DC14 results therefore cannot
support a general exclusion of spherical dark matter.
