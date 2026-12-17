# DDO 154 projected H I widths from hydrostatic gas

Grammar job 1766960 completed successfully in 10 seconds. The calculation uses the baseline 256 cubed hydrostatic state from each gravity model and projects cell masses into the observed AW605 WCS, convolving with each native restoring beam. It uses the registered position angle 226.1 degrees and inclination 67.9 degrees with separate inclination shifts of −5, −2, 0, 2 and 5 degrees. The intrinsic gas surface profile remains fixed in these geometry sensitivity tests. The projection conserves the summed mass to relative tolerance 3e-12.

The primary-beam corrected integrated H I maps use AIPS REMAG to replace masked pixels with zeros. The exact blank counts in both FITS headers match the count of zero pixels. Model and observed widths use the same nonzero observational pixel mask and retain signed observed intensities. Each width is the flux-weighted central RMS minor-axis coordinate in a major-axis strip of half-width 15 arcsec and a minor-axis extent of ±180 arcsec. Model coverage is recorded separately. The two weightings share the same underlying data.

| Natural beam, strip centre | Measured RMS width (arcsec) | NFW | QUMOND | FDM |
| ---: | ---: | ---: | ---: | ---: |
| −300 arcsec | 74.92 | 65.93 | 54.91 | 65.99 |
| −240 arcsec | 75.72 | 69.54 | 60.29 | 69.58 |
| −120 arcsec | 69.60 | 64.88 | 61.86 | 64.86 |
| +120 arcsec | 65.50 | 64.88 | 61.87 | 64.87 |
| +240 arcsec | 63.67 | 68.87 | 59.95 | 68.92 |
| +300 arcsec | 61.85 | 66.84 | 55.20 | 66.91 |

At the nominal inclination, model widths at ±300 arcsec differ by about 11–12 arcsec between NFW/FDM and QUMOND in both weightings. At these strips, the sampled model width ranges remain disjoint over shifts of ±2 degrees, but overlap over ±5 degrees. The observed widths have a 13.07 arcsec difference between the two sides in the natural beam and 11.74 arcsec in the robust beam. The prediction therefore requires independent inclination, warp, velocity-dispersion anisotropy and gas distribution constraints. The smooth radial profile is derived from the same galaxy, and the widths do not provide an independent statistical test or an inference on an FDM particle mass.

The [full table](widths.csv) includes all strips, both weightings, the inclination grid, and the model mask coverage. The [report](report.txt) also records the fractions of gas with negative squared rotation velocities over the full candidate and within the last observed radius. Grid and box sensitivity of the intrinsic thickness are checked in the corresponding equilibrium archive, and the higher-resolution density fields were not projected. No snapshots or backup files were written.
