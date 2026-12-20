# Stellar inclinations at two radii in the DR2 high-resolution extension

Apply the [gas imaging screen](results/rar_p2_hi43_1789516/README.md)
to all 17 positions outside the DR10 footprint. Use the four with at
least five whole radial beam widths under all seven gas fits and four
gas inclinations from 35 to 75 degrees. Keep the original decisions
unchanged. These objects have prior imaging exposure. NGC 5088 also has
[conditional model predictions](results/rar_p2_s4g_force_1790220/README.md).
This is a feasibility test. Do not read any rotation velocities,
spectral data or new H I products.

Fit the sky-subtracted stellar distribution in g and z and, for NGC 5088,
at 3.6 microns. Select the pixels with the same outer z ellipse in each
band at semimajor axes of 2–4 and 4–6 beam widths. Check an alternative
window with the projected H I axis ratio and position angle. Measure the
stellar shape independently in each window, allowing a local exponential
profile with a tilted background plane. Check centre changes and a
flat background. Use eight deletions of pairs of opposing angular sectors
to estimate sensitivity to non-axisymmetric structure. Use the mask
and 3 arcsec median binning, and check the estimator on synthetic
ellipses with inclination and PA different from those of the window.

For each fit report both the apparent axis ratio and the inclination
at an assumed intrinsic axis ratio of 0.2. Show sensitivity to 0.1
and 0.25 as well. Flag poorly supported fits, solutions near parameter
bounds and gradients consistent with zero under sector deletion.
Check whether bands agree within 2° in inclination in both windows and
whether each sector estimate and fit variant is similarly stable.
This scale comes from the [NGC 5105 experiment](fire_ngc5105_spectra_2026-12-21.md)
and is an illustrative precision target. Neither inter-band agreement
nor a small jackknife scatter demonstrates that the gas and stars
share the same inclination. Do not interpret a photometric twist as a
measured gas warp or use this screen to release any velocities.
