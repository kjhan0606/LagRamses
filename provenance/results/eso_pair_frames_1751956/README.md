# Opposite-ray feasibility in the original stellar M/L variable

The [verification program](../../tools/eso_pair_frames.py) reads only
the archived gas and stellar accelerations from the two mesh spacings.
No new gravity solve or observed velocity enters. The acceleration at
stellar mass-to-light ratio u is G + 2u S, where S was computed at
u = 0.5. Every positivity or ratio condition sets a lower or upper
bound on u or gives a consistency check independent of u. The calculation
does not compactify the interval or divide one acceleration by another.

All 18 covered combinations of galaxy, mesh, and triplet at the infrared
origins are checked in two ranges of u and in three frame selections.
For the joint frames, all finite minimum discrepancies reproduce
the earlier bounds within 1e-10 dex. The checks also compare the
two unrestricted threshold decisions. The [frame table](products/frames.csv)
records nonnegativity separately from the limits on pair differences.
The bounds apply to the joint requirement across both H I maps.

Grammar 1751956 completed on grammar084 in 3 s with a peak step RSS
of 103924 KiB. The two parents are part of the pinned Git revision.
All 108 rows fail both thresholds. Even without origin subtraction the
smallest unrestricted lower bounds across covered triplets at 250 and
125 pc are 0.11690 and 0.13825 dex for ESO 300-G014 and 0.20185 and
0.35281 dex for ESO 302-G014.

Only ESO 302-G014 on the 125 pc mesh lacks a nonnegative solution for
stellar M/L from 0.3 through 0.7. The [outward samples](products/outward.csv)
lie at 8 arcsec in the origin-subtracted field based on the r10_t00 map.
At 151.875 degrees from the major axis the signed inward acceleration
changes from −3.274 to −2.264 in units of 10⁻¹² m/s² between the two
endpoints. Linearity excludes every intermediate value. Two adjacent
azimuths also fail. The radius lies below the beam major axis of
26.90 arcsec. The signs describe the adopted mass reconstruction and
do not establish outward motion in the galaxy.
