# DDO 154 H I maps for the fixed-source comparison

The existing Leroy profile reaches 1.315 kpc at the SPARC distance of 4.04 Mpc. It covers one of the 11 SPARC points from 1.48 to 5.92 kpc that meet the adopted radius and velocity-error cuts. Two LITTLE THINGS moment-zero maps now provide input for assessing the more extended gas distribution. The original FITS files are preserved under `/home/kjhan/BackUP/rar/data/littlethings/ddo154/` and identified by [their SHA-256 checksums](inputs.sha256). [NRAO source archive](https://bulk.cv.nrao.edu/littlethings/ddo154/HI/) · [Survey and reduction](https://doi.org/10.1088/0004-6256/144/5/134)

Both FITS files passed Astropy's structure check. Each contains a 1024 × 1024 sky image on a 1.5 arcsec pixel grid in Jy beam⁻¹ m s⁻¹. The H I rest frequency is 1,420,405,750 Hz. The primary beam correction appears in the AIPS history. The restoring beams are stored in the AIPS CLEAN history.

| File | Weighting | Restoring beam (arcsec) | Beam PA (deg) | Blanks replaced with zero |
| --- | --- | ---: | ---: | ---: |
| `DDO154_NA_X0_P_R.FITS` | Natural | 14.0904 × 12.62376 | −58.11 | 848,052 |
| `DDO154_R_X0_P_R.FITS` | Robust | 7.93548 × 6.26796 | −87.20 | 849,704 |

The AIPS REMAG records explicitly identify zero as the replacement value. The map values alone cannot distinguish blanked pixels from true zero measured intensity. The robust map also records using the natural-weighted master image for masking. Agreement between the two maps would therefore measure sensitivity to weighting and angular resolution on shared data. It would not be an independent confirmation of a gas feature. The signs of the remaining intensity values and the blanking footprint must be accounted for before deriving a face-on surface-density profile.

Iorio et al. fit a 15 arcsec smoothed natural-weighted cube. They report an outer fit radius of 390 arcsec (7.0 kpc at 3.7 Mpc) and a radial variation in the H I position angle. Their derived mean inclination and position angle are 67.9° and 226.1°. Their discussion of pressure support and the radial geometry provides a check on a constant-geometry extraction, which would be a sensitivity case. When comparing with SPARC, use the angular radii to put the data at a common distance and keep the inclination and pressure-support conventions explicit. [Iorio et al., Tables 1–2 and Section 5](https://arxiv.org/html/1611.03865) · [SPARC mass models](https://astroweb.case.edu/SPARC/)

To use these maps in the force calculation, preserve the blanking information or quantify the resulting uncertainty, compare the integrated H I mass and radial extent against the survey analysis at a common distance, and apply the helium correction only once. Use the same stellar and gas model for the Newtonian and QUMOND solves. No DDO 154 density reconstruction or gravity solution was run for this input inventory.
