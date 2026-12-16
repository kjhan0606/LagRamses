# WALLABY actual beam and opposing-ray geometry

Grammar job 1765088 completed and verified all 22
[registered moment-zero FITS files](../wallaby_dr2_mom0_inputs).
The maps are celestial RA/Dec images with integrated-intensity
units of Jy Hz per beam. No velocity files were read. The
geometry checker uses the elliptical beam from each FITS header
and the positive connected component of the H I intensity.
The test uses 11 opposing ray pairs at 40, 72 and 104 arcsec
and the nominal H I and S4G centres. It varies the disc-plane
proxy about the H I second moments by 0 or ±0.05 in apparent
axis ratio and 0 or ±5 degrees in orientation. This gives 18
scenarios per galaxy.

| Galaxy | Complete support and two directional beams per gap | Nominal H I centre | Nominal S4G centre |
| --- | ---: | --- | --- |
| NGC 4808 | 9 of 18 | 11, 11, 10 | 11, 10, 11 |
| PGC 045650 | 8 of 18 | 11, 11, 10 | 11, 11, 11 |
| NGC 5054 | 8 of 18 | 11, 11, 10 | 11, 11, 9 |

The final two columns give the numbers of covered ray pairs
in increasing radial order at nominal orientation and axis
ratio. At that orientation the maximum directional beams for
the three galaxies are 14.97, 14.68, and 14.51 arcsec in the
inclination-corrected plane, below the 16 arcsec limit. Missing
emission support drives the nominal failures. No galaxy has
complete coverage across every scenario even at one nominal
directional beam per gap. PGC 045650 passes at the nominal S4G
position only. The rule therefore leaves all three candidates
outside the independent velocity test at the fixed apertures.
A support hole marks the limit of the masked map and does
not establish vanishing H I density.
