# Standard-resolution WALLABY comparison maps

The three [public WALLABY DR2 standard source planes](https://doi.org/10.25919/qw7w-tn96)
match NGC 4808, PGC 045650 and NGC 5054 in the high-resolution
catalogue. The targets are the three galaxies that passed some
of the two-beam checks at the original radii in the [high-resolution
analysis](../rar_wallaby_mom0_geometry_1765088). The data fetch
requests only the integrated H I maps from the source data plane
tagged as an image in CADC. No velocity, spectra or cube data
enter the comparison. The three map files occupy 192,960 bytes
and are stored in data/wallaby/dr2_standard_mom0.

The check places the same fixed apertures and geometry variants
on the high- and standard-resolution maps. Additional detections
at standard resolution measure the coverage of that map and can
include beam mixing or flux present below the high-resolution
sensitivity. Flux comparisons sum the positive main component
in the same deprojected aperture and convert Jy Hz per beam to
Jy Hz using the projected pixel and Gaussian beam areas.
Standard-resolution detections are not treated as high-resolution
velocity measurements.
