# SkyMapper imaging metadata outside DR10

Grammar 1789506 queried the [SkyMapper DR4 service](https://skymapper.anu.edu.au/how-to-access/)
for all 17 priority positions without a DR10 centre and one archive control
position. All queries returned exposure tables for a six-arcminute field.
Every target has a main-survey exposure of at least 90 s and positive
reported FWHM in g and z. Six targets lack such an r exposure. The
metadata alone cannot establish usable surface brightness or a counterpart.
The g and z bands are common to all 17. The diameter estimates in the
[H I assessment](../rar_p2_hi43_1789516/) motivate a larger requested
field when the largest supported diameter plus eight beam widths exceeds
six arcminutes. Image and mask quality must be checked on the cutouts.

The job uses public coordinates and image metadata only. Source and
output manifests passed on Grammar. The compact archive includes the
original response tables and the output manifest.
