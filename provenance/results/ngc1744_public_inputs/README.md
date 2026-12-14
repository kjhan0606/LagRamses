# NGC 1744 source products from MHONGOOSE and S⁴G

We retrieved the two primary-beam-corrected H I moment-zero maps and the companion projected masks and primary beams for J0459-26. The six files are in `/home/kjhan/BackUP/rar/data/mhongoose/ngc1744`. Their byte counts agree with the release and Astropy FITS verification passed. The stellar source file is the S⁴G fixed-ellipse 3.6 micron profile noted in the [catalogue screen](../rar_feature_sample_20261203/README.md). The [input manifest](inputs.sha256) covers all seven inputs. No velocity field or cube was downloaded in the source-data check. [MHONGOOSE Deep Data Release 2](https://drive.google.com/drive/folders/1fK_N3-CgGhL1HKbdgivMy01wQHiIWTx_) · [S⁴G P3 profile](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC1744/P3/)

The FITS moment-zero headers use Jy beam⁻¹ m s⁻¹. We propagated the Gaussian restoring-beam ellipse to disc coordinates at an inclination of 62°, position angle of 162° east of north, and distance of 9.3 Mpc. [Published orientation](https://arxiv.org/html/2606.18104#S3) · [Published distance](https://arxiv.org/html/2404.01774#S2.T1)

| Weighting | Map dimensions | Sky beam (arcsec) | Beam PA | Disc-plane beam (kpc) |
| --- | ---: | ---: | ---: | ---: |
| r00_t00 | 2700 × 2700 | 8.03 × 7.16 | 145.35° | 0.695 × 0.358 |
| r10_t00 | 1080 × 1080 | 26.54 × 19.13 | 134.62° | 2.040 × 1.078 |

The finer map resolves smaller structures, while the coarser map supplies a check on flux and large-scale structure. The projected masks remain to be compared with the intensity footprints, including annular coverage and flux at each resolution. The beam ellipses measure geometric resolution. A usable kinematic radial range must also account for noise, projection, and correlations in a fit to the cube. The data check does not select a primary triplet.

## Staged annular coverage measurement

The [Grammar job](../../tools/ngc1744_hi_profiles.sbatch) verifies the input hashes, then checks that the three sky grids agree within each weighting. The [profile program](../../tools/eso444_mhongoose_hi.py) compares the projected mask with the detected intensity footprint and measures signed H I mass and the source-mask area fraction in 16-arcsec annuli from 0 to 640 arcsec. The 16-arcsec interval samples the finer map at about one deprojected major-axis beam width and oversamples the coarser map. Adjacent annuli can be correlated. The 640-arcsec edge is a measurement limit. The program reports the total detected mass from the full map as well as the mass enclosed within the profile edge, so any detected flux outside the profile can be checked. The run uses a fixed centre and orientation from the deep profile analysis. The job requests one CPU, 2 GiB, and five minutes on Grammar and writes compact CSV and JSON products without snapshots.

## Two-dimensional stellar light

The S⁴G archive supplies the original 3.6 micron mosaic, the ICA old-stellar light image, and the ICA mask for the same Spitzer observation (AOR 22528768). We retrieved all three and verified their FITS headers. The ICA and mask arrays share a 956 × 770 TAN grid at 0.75 arcsec per pixel. The original mosaic covers a larger area on a 1721 × 1386 grid. The original and ICA images have different reference coordinates and pixel origins, so a comparison requires sky-coordinate registration and a common aperture. The mask has the same sky grid as the ICA product. The images are archived by checksum in [stellar_images.sha256](stellar_images.sha256). [S⁴G data access](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC1744.html)

S⁴G classifies NGC 1744 as a barred spiral, SB(s)d. The ICA stellar light retains the two-dimensional structure and enables a comparison of the predicted radial and tangential forces with an azimuthally averaged stellar model. Using all sectors in a published H I surface-density profile does not establish circular flow near the stellar bar. The stellar light still requires a mass-to-light ratio, a vertical profile, and checks on the ICA footprint and total flux before constructing a gravity source. [S⁴G morphology atlas](https://www.oulu.fi/astronomy/S4G_STRUCTURES/atlas_4.html)

## Independent bar-size estimates

The bar radius for NGC 1744 is 1.07 kpc in the TYPHOON analysis, based on near-infrared isophotes and the geometry and distance adopted by that study. Rescaling only the distance from 9.9 to 9.3 Mpc gives 1.01 kpc. The Carnegie-Irvine Galaxy Survey lists an intrinsic bar radius of 53.81 ± 3.00 arcsec, or 2.43 ± 0.14 kpc at 9.3 Mpc. The CGS table already deprojects the angular radius. The two photometric definitions and viewing geometries remain distinct after rescaling the distance. [TYPHOON, Table 1 and Appendix B](https://arxiv.org/pdf/2212.10751) · [CGS bar radius, Table 4 and column notes](https://cgs.obs.carnegiescience.edu/CGS/publication_material/CGS2_table4.pdf)

The estimates provide two scales for an inner-radius sensitivity check after the H I coverage is known. For example, using the larger central bar estimate and leaving one fine-map major-axis beam width beyond the bar gives an inner edge near 3.12 kpc. A triplet beginning there would require reliable coverage to about 5.90 kpc if both spacings were two fine-map beam widths. These geometric estimates do not specify the radial extent of streaming motions. No triplet is registered and no velocity data were opened.

The two projected masks label multiple objects. Label 1 is centred within 0.71 arcmin of the adopted centre in both maps. Label 2 lies about 32.75 arcmin away and has 210 and 173 nonzero moment-zero pixels in the fine and coarse maps. Labels farther out have no finite primary-beam-corrected intensities. We verified that the nonzero finite pixels agree with the finite portions of the labelled footprints. The prepared job retains label 1 only (73,411 fine and 15,091 coarse pixels). The original binary-mask checks for ESO 444-G084 still pass on the actual inputs. [Deep Data Release 2 instructions](https://drive.google.com/file/d/1O34h8T16OsyUq-Q-xQ9GbO3HkU41GnEK/view)

## Stellar input choice and aperture normalization

The S⁴G P5 summary gives NGC 1744 an ICA quality flag of 3, the lowest visual quality category. The nominal stellar fraction of 0.684 applies to the 199.5-arcsec ICA analysis aperture. We will use the original 3.6 micron mosaic and mask as the starting photometric input, with the ICA decomposition reserved for sensitivity checks. The P2 foreground mask shares the P1 image shape (1721 × 1386), reference coordinates, reference pixel, and linear WCS. Both specify the same Spitzer observation. [P5 quality table](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/P5_table.txt) · [Mask documentation](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/pipelines_readme.html)

The aperture-corrected fixed-ellipse P3 curve of growth gives the enclosed light below, interpolating in flux. The ellipses follow the P3 photometric geometry. At 9.3 Mpc the tabulated angular semimajor axes corresponding to 3.12 and 5.90 kpc are 69.2 and 130.9 arcsec. The ratio of local isophotal intensity to the P3 sky term exceeds 16 at both apertures. A sky subtraction and common-aperture flux comparison for the 2D mosaic remain to be done before preparing a mass map. [P3 photometry](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC1744/P3/) · [Verified image hashes](stellar_images.sha256)

| P3 semimajor axis (arcsec) | Cumulative 3.6 micron flux (mJy) | Isophotal intensity / P3 sky term |
| --- | ---: | ---: |
| 69.2 | 30.08 | 41.9 |
| 130.9 | 54.89 | 16.0 |
| 199.5 | 66.90 | 3.83 |
| 216.0 | 68.22 | 3.06 |
| 342.0 | 71.25 | 0.58 |

## Staged original-image flux comparison

The IRSA S⁴G catalogue lists an IRAC1 sky level of 0.041357 MJy sr⁻¹ and a large-scale sky RMS of 0.003299 MJy sr⁻¹ for NGC 1744. The centre from the one-based P3 image coordinates agrees with the catalogue position after transformation through the linear P1 WCS. The [Grammar job](../../tools/ngc1744_stellar_photometry.sbatch) uses the fixed P3 ellipses at 69.2, 130.9, 199.5, and 216.0 arcsec. It subtracts the catalogue sky from the P1 mosaic, restores the area of masked or missing pixels with the mean of the valid pixels in each 2-arcsec shell, and propagates the large-scale sky term coherently over each aperture. It compares the integrated flux with the *uncorrected* P3 aperture magnitude and also reports the aperture-corrected P3 value. The mask restoration is used for this normalization diagnostic. The 2D force source will require a separate treatment of missing azimuthal structure. The job requests one CPU, 2 GiB, and five minutes. It writes small tables without snapshots or velocity inputs. [S⁴G catalogue](https://doi.org/10.26131/IRSA335) · [Photometry input checksums](photometry.sha256)

The original image and foreground mask leave usable pixels in every 2-arcsec shell in the staged apertures. The masked or missing fractions are 0.52%, 1.95%, 6.38%, and 7.63% at the four increasing semimajor axes. The S⁴G photometric centre is offset by 11.95 arcsec (0.54 kpc projected) from the adopted H I kinematic centre. Projecting the same offset into the fixed H I disc geometry gives 0.17 kpc along the major axis and 1.09 kpc along the minor axis. The values compare two adopted centres and do not establish a physical displacement. For a fair bar test, the 2D and circularized stellar maps should use the same stellar centre and the same placement relative to the gas. Centring both components together is a separate sensitivity case. The preflight used pixel availability and catalogue positions without measuring new aperture fluxes. [S⁴G catalogue](https://doi.org/10.26131/IRSA335) · [H I geometry](https://arxiv.org/html/2606.18104#S3)

## Paired centre diagnostic before velocity analysis

The photometry runner also stages a point-symmetry comparison of the original 3.6 micron mosaic around the P3 and adopted H I centres. Use the H I inclination and position angle for both centres. The 13 annuli from 0 to 208 arcsec match the first 13 H I bins. They sample stellar light and do not define a kinematic triplet.

At each image-plane offset, sample the two opposite positions around each centre by bilinear interpolation. Use an offset only when all four samples have valid interpolation support. The common fraction counts the retained offset pairs relative to the full offset grid in the annulus. The statistic divides the sum of absolute differences between opposite intensities by their total sky-subtracted light. A nonpositive denominator gives no value. Report the coherent sky shifts of plus and minus one large-scale sky RMS separately. The unnormalized differences do not depend on a constant sky. Pixel pairs share interpolation weights and the image point spread function, so their count cannot supply an independent-sample error.

An exactly point-symmetric bar contributes no odd residual about its centre. Intrinsic asymmetry, residual foreground sources and noise can change the result. Preserve both centres for the force sensitivity analysis and avoid selecting a centre by agreement with either gravity model. The [synthetic tests](../../tools/test_ngc1744_stellar_photometry.py) cover a displaced centre, shared mask, missing pixels and nonpositive flux.

## Matched stellar light maps for force comparisons

The [photometry runner](../../tools/ngc1744_stellar_photometry.sbatch) stages two sets of signed flux samples within 208 arcsec, one about each centre. The [map builder](../../tools/ngc1744_light_maps.py) retains the native pixels in disc coordinates, with projected pixel solid angle used to convert sky-subtracted brightness to mJy. Each archive records the major and minor coordinates in arcsec relative to its own origin and a Boolean mask of measured samples. Use the two pixel origins and the east/north matrix in geometry.json to place the P3 origin relative to the H I centre before comparing forces. Keep that placement identical for both members of a pair.

Within each 4-arcsec shell, fit a constant, a linear radial term and sine and cosine terms of orders one and two to the valid pixels. Predict missing samples only. A separate fill uses the observed shell mean. Each restored map has a circular control with the same total flux per shell, distributed uniformly over the native pixel centres in that shell. This controls the radial profile at the shell width. The difference includes all angular structure and sub-shell radial variation. It does not isolate a bar uniquely. The CSV tables report fit conditioning, measured area in pixels, signed flux, negative contributions and the response to a coherent sky offset.

These are intermediate light products. Conversion to a gravitational source requires checking the photometric normalization, negative flux, truncation beyond 208 arcsec, mask sensitivity, mass-to-light ratio and vertical structure. The runner neither clips negative flux nor reads rotation speeds.
