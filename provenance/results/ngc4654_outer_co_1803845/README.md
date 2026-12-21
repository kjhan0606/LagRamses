# Can PHANGS–ALMA fill the missing outer position of NGC 4654?

The [registered positions](../ngc4654_outer_line_1803595/outer_sites.csv) are opposite points 104 arcsec from the S4G centre for the position-angle trial with the northwestern point outside the retrieved MUSE fields. Grammar job 1803845 sampled the [PHANGS–ALMA CO(2–1) integrated intensities and their uncertainties](https://www.canfar.net/storage/vault/list/phangs/RELEASES/PHANGS-ALMA/by_galaxy/ngc4654) at those same positions. The filenames and checksums are recorded in maps.sha256.input. The PHANGS broad and strict masks are two reductions of the same emission. The circular restoring beam has FWHM 1.715 arcsec. No observed velocities were read.

| Position angle | Broad intensity / error | Strict intensity / error | Separation to nearest pixel at or above three times its uncertainty (broad / strict) |
| --- | ---: | ---: | ---: |
| Southeast, 115° | 15.80 | 19.42 | 0.23 / 0.23 arcsec |
| Northwest, 295° | 0.00 | 0.00 | 8.62 / 8.79 arcsec |

Both positions fall on the sky grid. In each mask all eight pixel centres within half a beam FWHM of the southeastern position pass the threshold. All nine such pixels at the northwestern position have a finite intensity and positive finite uncertainty, and none passes. The nearest qualifying pixel is about five beam widths away. These correlated pixels count sampling coverage. A zero in a masked moment map cannot establish an absence of molecular gas or rule out a signal in a deeper spectrum.

The southeastern detection does not supply a line centroid at the missing northwestern position. Combining these public moment maps with the existing MUSE footprint therefore leaves the bilateral aperture requirement unmet. Moving the aperture to brighter emission would change the preregistered geometry. No model preference or measured rotation speed follows from this check.
