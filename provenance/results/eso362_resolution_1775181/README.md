# Why ESO 362-G011 does not enter the four-radius test

Grammar 1775181 repeated the [joint coverage check](../mhongoose_scaled_light_1775158)
at 40, 96, 152 and 208 arcsec in the two DR3 maps. The 45 geometry
trials use the same centres and orientations on both maps. All r05
pair indices and the maximum projected beam agree with job 1775158.
The finer image uses the independently matched source label. Only
intensity, primary beam and label images entered the calculation.

| Map | Largest projected FWHM (arcsec) | Common opposing pairs per radius | All four | Failure |
|---|---:|---|---:|---|
| r05 | 31.844 | 11, 11, 11, 7 | 7 | Two FWHM exceed the 56 arcsec spacing |
| r00 | 18.721 | 11, 11, 11, 0 | 0 | No common pair at 208 arcsec |

The zero refers to the intersection over geometry trials and reflection
symmetry. It does not imply zero H I flux. The finer map covers the first
three radii, which allow only one independent linear contrast after
removing the constant and slope. Dropping the outer aperture would
change the stated test. Neither map supplies all four radii with the
required angular support and resolution. Do not combine their coverage
flags as if both maps had the finer beam.

The [eleven-galaxy screen](../mhongoose_scaled_1775143) therefore supplies
no new four-radius candidate beyond IC 1954 and NGC 1672. IC 1954 fails
the combined geometry check. NGC 1672 passes that check but its bar
affects the inner windows, and [the outer CO footprint](../mhongoose_ngc1672_outer_1766068)
does not cover the outer triplet. No resolved speeds were opened and
none of these selection results favors a gravity law.
