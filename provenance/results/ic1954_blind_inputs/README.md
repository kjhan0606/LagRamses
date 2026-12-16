# IC 1954 predictions before opening velocities

Use the three fixed DR3 radii 40, 72 and 104 arcsec at 12.8 Mpc.
Use the intersection of the pre-existing fine H I coverage across the two
orientation families and the two centres, including the perturbations
used in the imaging audit. Evaluate the nominal H I and S4G orientations
about both centres. All predictions share the recovered angular mask.
For independent tests of azimuthal geometry, report each opposing ray
pair and its largest Newtonian acceleration difference across the three
rings. Apply the existing 0.03 and 0.05 dex matching cuts without
reselecting the apertures. Report the whole mask even if the cuts leave
few pairs.

Use the S4G 3.6 micron light with M/L = 0.5 and the fine MHONGOOSE
intensity map with a 1.33 helium correction. Use the public native
PHANGS–ALMA CO(2–1) broad-mask moment-zero image combining the 12 m,
7 m and total-power arrays (1.565 arcsec beam). The nominal molecular
conversion is 4.35/0.65 solar masses per (K km/s pc²), including helium.
Use the projected area of each pixel to obtain detected molecular mass.
Vary that mass by factors of 0.5 and 2, with a zero-CO diagnostic. Preserve
the signed flux in the detected footprint by the same annular
redistribution as H I. Flux outside the detected CO footprint and
spatial variation of the conversion remain uncertain. Use exponential
stellar and combined gas heights of 0.30 and 0.20 kpc.

Solve the discretized Newton and QUMOND equations in a periodic box
of side 64 kpc at 256³ and 512³ with the nominal CO conversion. Use
512³ for the CO sensitivity. Sample acceleration relative to the
chosen centre. Report the fixed photometric NFW mean and the prespecified
halo scatter (±0.15 dex in the stellar-to-halo relation and ±0.11 dex in
concentration) alongside a DC14 response of the same parent halo when
the three radii lie in its calibration domain. These are conditional
force predictions for a static disc. The NFW and DC14 predictions need
no rotation fit. The three-ring bend is the middle value minus linear
interpolation of the two neighbours in circular speed, and the same
contrast in log acceleration versus log radius. The quoted speeds are
force-equivalent, without a streaming or pressure model.

The [PHANGS–ALMA portal](https://almascience.nrao.edu/alma-data/lp/PHANGS)
describes the CO release. The [exact CO map](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/files/vault/phangs/RELEASES/PHANGS-ALMA/by_galaxy/ic1954/ic1954_12m+7m+tp_co21_broad_mom0.fits)
is identified by its checksum. Use [the existing DR3/S4G photometry
registration](../mhongoose_dr3_screen_inputs) and the
[high-resolution test](../mhongoose_dr3_photometry_1765694).

Keep signed force samples when a direction is outward. A non-positive
opposing ray excludes that pair from the match and odd logarithmic
contrast. The even pair contrast uses the signed pair mean and the
common-mask contrast uses the signed sector mean. Either requires
positive means across the three radii. Store counts of non-positive
samples and leave undefined logarithmic statistics blank.

### Spatial control following the blind prediction

Use the same nominal images, deprojections, centres, radii and common
azimuths. Solve 512³ in 64 kpc, 768³ in 64 kpc, and 768³ in 96 kpc.
The first two compare resolution at fixed box width. The first and
third compare periodic box width at fixed 125 pc cell size. Keep the
physical source footprint and pixel scales fixed when changing box
width. Report the signed inward force at each ray before and after
translation to the accelerating centre. This permits separate checks
on the odd force and the centre subtraction. The mass-to-light and
CO factors remain at their registered nominal values. No velocities
are opened for this calculation.
