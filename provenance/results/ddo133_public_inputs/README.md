# DDO 133 as a second external candidate

DDO 52 remains the first prospective comparison. DDO 133 is a candidate for a subsequent prediction using the same primary method. DDO 133 lies outside the SPARC coordinate match and has 15 released LITTLE THINGS rings from 11 to 165 arcsec at a distance of 3.5 Mpc. The ten rings outside 1 kpc run from 66 to 165 arcsec or 1.12 to 2.80 kpc. We read only the two radius columns and the mean inclination from the released ring table. The one-kpc lower radius is a planning selection shared with earlier pilot work. The shape statistic and final ring selection still depend on the checked mass map and available angular resolution. [Coordinate crossmatch](../rar_feature_sample_20261203/summary.json) · [Iorio et al., Tables 1 and 2](https://arxiv.org/html/1611.03865#S2.T1)

The published kinematic analysis used a robust-weighted cube with a beam near 12.4 × 10.8 arcsec. The 11-arcsec ring spacing is smaller than the major axis of the sky beam. The intrinsic radial resolution also depends on deprojection and the relative beam and disc orientation. Adjacent ring velocities require allowance for covariance. Iorio et al. give a mean inclination of 38.9 degrees and use a radially varying position angle. The inner position angle approaches 20 degrees and the outer disc approaches zero. Their analysis reports evidence of bar-region noncircular motion. A mass-model sensitivity calculation should retain the azimuthal information, check both reductions of the H I map, and propagate the geometry uncertainty into the velocity comparison. [Iorio et al., DDO 133 notes](https://arxiv.org/html/1611.03865#S5)

DDO 47 extends to 5.29 kpc and lies outside the SPARC coordinate match. Iorio et al. flag the speeds inside 120 arcsec because of possible noncircular motion and an H I hole on the approaching side. The seven released radii from 120 to 210 arcsec are spaced by 15 arcsec. Iorio et al. use the natural cube with a 16.1 × 15.3 arcsec sky beam and a mean H I inclination of 37.4°. The conservative disc-plane beam bound is the sky major-axis width divided by the cosine of inclination. The bound is 20.27 arcsec at 37.4°. Requiring both spacings to exceed twice the bound leaves only 120, 165, and 210 arcsec. Moving the inner limit one such beam beyond 120 arcsec leaves no triplet. As an inclination sensitivity check, the approximately 55° value discussed by Iorio et al. raises the bound to 28.07 arcsec. No triplet meets both spacing bounds at that inclination. These are conservative geometric checks and do not measure ring covariance or the extent of the H I hole in the outer fits. A model comparison also needs an independent optical stellar mass calibration. The screen used only the angular-radius column and the published fit geometry. No primary triplet was selected. [Iorio et al., fit geometry and galaxy notes](https://arxiv.org/html/1611.03865#S5) · [NRAO DDO 47 products](https://science.nrao.edu/science/surveys/littlethings/data/d47.html)

## Verified files

The three public files are stored under /home/kjhan/BackUP/rar/data/littlethings/ddo133. FITS verification passed and all three headers define celestial coordinates.

| File | Verified map format |
| --- | --- |
| DDO133_NA_X0_P_R.FITS | Primary-beam-corrected natural-weighted H I moment zero, 1024 × 1024, Jy beam⁻¹ m s⁻¹ |
| DDO133_R_X0_P_R.FITS | Primary-beam-corrected robust-weighted H I moment zero, 1024 × 1024, Jy beam⁻¹ m s⁻¹ |
| ddo133_irac1.fits | Spitzer IRAC channel 1, 1983 × 1964, MJy sr⁻¹ |

The restoring beams from the AIPS CLEAN headers are 19.17 × 18.13 arcsec at PA −83.95 degrees for the natural map and 12.36 × 10.78 arcsec at PA −87.87 degrees for the robust map. The maps are observation products. Deriving a baryonic mass map requires foreground masking and sky subtraction for the stellar light, H I flux conversion and helium correction, and an adopted three-dimensional disc geometry. The archive here records the file identities and does not use the released velocity values. [Original H I maps](https://things.cv.nrao.edu/littlethings/ddo133/HI/) · [Original IRAC data](https://science.nrao.edu/science/surveys/littlethings/data/d133.html) · [Local checksums](maps.sha256)

## Angular resolution on the disc plane

We transformed the released CLEAN beam covariance to disc coordinates at the mean inclination of 38.9° and at each of the two trial position angles. The table lists the FWHM on the transformed ellipse and the number of triplets with both pairwise adjacent spacings at least one or two major-axis FWHM. The counts use all 120 ordered triplets from the ten distinct radii outside 1 kpc. The major-axis FWHM bounds the beam width in any radial direction.

| H I weighting | Disc PA | Disc-plane beam (arcsec) | Triplets at least one FWHM apart | Triplets at least two FWHM apart |
| --- | ---: | ---: | ---: | ---: |
| Natural | 0° | 24.62 × 18.14 | 20 | 0 |
| Natural | 20° | 24.57 × 18.17 | 20 | 0 |
| Robust | 0° | 15.88 × 10.78 | 56 | 20 |
| Robust | 20° | 15.75 × 10.87 | 56 | 20 |

The largest possible smaller spacing in a triplet is 44 arcsec (0.747 kpc). No triplet reaches two natural-beam widths when the largest disc-plane beam width is used. Twenty reach two robust-beam widths for either trial orientation. Beam spacing alone does not give the covariance of the tilted-ring velocities. The counts characterize angular resolution and do not select the primary triplet. We used only the map headers, ring radii, and adopted projection. [Beam covariance](../../tools/ddo52_hi_common_beam.py) · [Disc projection](../../tools/ddo52_baryon_inputs.py)

## Annular map checks

The staged Grammar job measures the three maps on the published ring grid at a fixed inclination of 38.9 degrees. It repeats the projection with position angles of 0 and 20 degrees to bracket the effect of the reported orientation change. The two projections test sensitivity to a fixed position angle. They do not construct a warped three-dimensional disc. The job verifies the released map and table checksums and uses only the first table column (angular radius). It emits signed H I surface densities, finite pixel coverage and raw IRAC medians. The raw medians require sky subtraction, foreground masking and a stellar mass-to-light calibration before use as a mass model. The H I surface densities measure hydrogen only. [Analysis script](../../tools/ddo133_baryon_inputs.py)

The batch job requests one CPU, 2 GiB of memory and five minutes. It reads existing maps and produces no simulation snapshots. Pass the full Git revision to the batch script when submitting it. [Batch script](../../tools/ddo133_baryon_inputs.sbatch)

## Stellar photometry

IRSA publishes DDO 133 as UGC 7698. Its S⁴G 3.6 μm mosaic, foreground mask and fixed-ellipse P3 profile are stored under the s4g subdirectory. Both FITS products passed FITS verification. The mosaic and mask share a 1713 × 1692 grid and the same reference coordinates. The NRAO and S⁴G mosaics use Spitzer observation 22561536. They provide separate reductions of one observation. Their astrometric agreement should be measured before transferring pixel mask labels between mosaics. In particular, the S⁴G FITS headers contain SIP coefficients without a SIP suffix on the projection. The tabulated photometry avoids any new image-to-image registration. [IRSA UGC 7698 release](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/UGC07698.html) · [Checksums](s4g.sha256)

The staged job writes a separate stellar luminosity table from aperture-corrected P3 cumulative AB magnitudes at the published H I shell edges. The first stellar shell extends inward to zero to include the unresolved centre. The apertures follow the native fixed stellar ellipses. The output retains signed shell fluxes and the P3 sky contribution to the isophotal uncertainty. There is no truncation or extrapolation of the outer stellar profile in this diagnostic. The aperture conversion adopts a solar absolute Vega magnitude of 3.24 and an IRAC zero point of 280.9 Jy. The input supplies light on native stellar ellipses and still needs a mass-to-light ratio, a treatment of sky-sensitive outer shells, and a three-dimensional stellar geometry before it can be passed to a gravity solver. [P3 column definitions](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/s4g_col.dat) · [IRAC calibration](https://irsa.ipac.caltech.edu/docs/knowledgebase/spitzer_irac.html)
