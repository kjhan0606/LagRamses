# Spatial overlap of compact H I templates near UGC 7913 and NGC 4668

Grammar 1804413 compared the SIMBAD positions of the primary PGC counterparts with all other entries in the 30 arcsec search cones of the two ambiguous fields. The elliptical Gaussian restoring beam comes from the DR1 moment-zero header. Angular separations use the catalogue positions; the axis along the pair determines the effective FWHM. The response is the beam amplitude at the other position divided by the peak for a point source. These values do not measure the fraction of H I flux in either object.

| Primary | Other catalogue entry | Separation (arcsec) | Separation (FWHM) | Relative beam response | Residual squared template norm (%) |
| --- | --- | ---: | ---: | ---: | ---: |
| Z  15-13 | LEDA 1095411 | 14.13 | 0.470 | 0.541 | 4.2–5.6 |
| NGC  4668 | IRAS 12429-0015 | 13.67 | 0.454 | 0.565 | 0.3–0.3 |
| NGC  4668 | 2SLAQ J124531.54-003224.0 | 22.30 | 0.740 | 0.219 | 8.5–13.1 |

The last column uses the actual pixel grid, the channel-count mask and diagonal weights proportional to the inverse square root of the number of selected channels. We integrated the Gaussian over nine subpixels and projected each normalized source template onto the orthogonal complement of the other compact templates and the beam-convolved axisymmetric disc profiles. We allowed signed linear perturbations of the annular brightness coefficients. The ranges span the outer-disc geometries in the g, r and z bands and relative singular-value cutoffs of 1e-8 and 1e-5. The mask admits almost all of the beam only where the tabulated coverage is close to one. The residual squared norm measures distinguishability in the adopted spatial metric. Beam-correlated noise, positional errors, genuine asymmetries and extended emission would require separate modelling for flux inference. No resolved velocity field, spectrum, or rotation curve entered. The [per-geometry table](overlap.csv) gives signed coordinate offsets, mask coverage, and the pairwise weighted overlap.

The underlying catalogue entries may correspond to different emission from the same galaxy. This calculation tests the spatial response at their reported positions and does not establish a distinct H I emitter.
