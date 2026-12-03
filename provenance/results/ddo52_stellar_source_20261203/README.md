# DDO 52 stellar surface density from 3.6 μm photometry

At 10.3 Mpc, our axisymmetric light profile has a total luminosity of 1.89 × 10⁸ solar luminosities in IRAC channel 1. A constant disc mass-to-light ratio of 0.5 gives 9.47 × 10⁷ solar masses. This candidate stellar source retains the S⁴G curve of growth in the inner disc and uses an exponential continuation where the measured light approaches the uncertainty in the sky. The source construction uses no rotation speeds. The [annular input](stellar_annuli.csv) gives face-on luminosity per square parsec and the stellar mass surface density for M/L = 0.5. Multiplying the luminosity column by another disc M/L gives the corresponding mass profile. [S⁴G data for UGC 4426](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/UGC04426.html) · [NRAO DDO 52 data](https://science.nrao.edu/science/surveys/littlethings/data/d52.html)

## Radial profile

We use the S⁴G fixed-ellipse P3 profile, sampled every 2 arcsec to 124 arcsec, with projected axis ratio 0.555 and PA 7.1°. We convert its aperture-corrected cumulative AB magnitudes (column 48) to flux, interpolate cumulative flux at the annulus edges, and difference adjacent apertures. Dividing each shell luminosity by its area in the disc plane gives the face-on density with the assumption of circular, thin rings. These are native stellar ellipses. The [H I annuli](../rar_feature_sample_20261203/README.md) use the same semimajor-axis sampling but their fitted inclination is 55.1° and PA is 6.5°. The shell edges include the central disc and extend to 5.62 kpc. The table also retains the measured shell fluxes throughout, including the faint outer disc. [S⁴G pipeline description](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/pipelines_readme.html) · [Profile columns](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/s4g_col.dat)

We varied the radius where the reconstruction changes from measured aperture photometry to an exponential. Moving radially outward on the 12 Iorio ring centres, the join is the last consecutive ring whose corrected isophotal intensity is at least a specified multiple of the P3 sky term (columns 43 and 49). This ratio assesses sky sensitivity only. We used a factor of three for the nominal source. At 63 arcsec (3.15 kpc), the join intensity is 0.00612 MJy/sr and the enclosed flux is 1.862 mJy. Outside the join we hold the exponential scale length at 0.84 kpc and match its intensity to that ring. Herrmann et al. measured a down-bending 3.6 μm profile with inner and outer scale lengths of 1.53 ± 0.28 and 0.84 ± 0.01 kpc, and a fitted break at 2.27 ± 0.58 kpc. Their fitted break and our sky-based transition serve different purposes. [Herrmann et al., Table 4](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/146/104)

| Required intensity / sky term | Join (arcsec) | Reconstructed total (mJy) | Flux assigned to exponential continuation |
| ---: | ---: | ---: | ---: |
| 2 | 72 | 2.599 | 21.9% |
| 3 | 63 | 2.536 | 26.6% |
| 4 | 54 | 2.512 | 35.0% |

For projected axis ratio q, join radius a, angular scale length h, and join intensity I, the flux of the continuation to infinity is proportional to 2π q I h (a+h). The [summary](summary.json) gives the conversion into mJy and the inputs for reproducing the profile. For a gravity source cut at the last tabulated edge, 4.30 × 10⁶ solar luminosities would be omitted. This light lies in the analytic tail. Gas and stellar disc thicknesses and the azimuthal distribution require separate choices for a 3D field calculation.

## Normalization from aperture photometry

| Photometric measurement or model | 3.6 μm flux (mJy) | Stellar mass for M/L = 0.5 (10⁷ solar masses) |
| --- | ---: | ---: |
| S⁴G published asymptotic magnitude 15.487 AB | 2.319 | 8.66 |
| S⁴G inner light with nominal outer continuation | 2.536 | 9.47 |
| Dale et al. published aperture | 4.30 ± 0.58 | 16.05 ± 2.17 |

Quoted mass errors on the Dale row propagate only its flux uncertainty. All entries use 10.3 Mpc and a solar absolute Vega magnitude of 3.24 with an IRAC zero point of 280.9 Jy. The published fluxes differ by a factor of 1.85. They use different reductions and photometric estimators of the same target. The S⁴G and NRAO FITS images share Spitzer observation identifier 22532352. [S⁴G catalogue](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/gator_docs/s4g_colDescriptions.html) · [Dale et al. aperture and flux catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJ/703/517) · [IRAC calibration](https://irsa.ipac.caltech.edu/docs/knowledgebase/spitzer_irac.html) · [Solar luminosity convention](https://arxiv.org/abs/1607.02145)

We applied the S⁴G hand-edited P2 mask to both images and repeated photometry in the Dale aperture (semiaxes 103 and 72.5 arcsec, PA 10°, centre 08h28m28.4s, +41°51′24″). The mask excludes 11.5% of the pixels in this aperture. We assign excluded pixels the mean of the retained pixels in the same radial bin, using 21 equal-width bins. The IRAC extended-source aperture correction is 0.9145. Three sky estimates use medians of unmasked pixels in elliptical annuli spanning 130–160, 160–190, and 190–220 arcsec. [IRAC extended-source aperture correction](https://irsa.ipac.caltech.edu/data/SPITZER/docs/irac/iracinstrumenthandbook/46/)

| Image | Flux before masking (mJy) | Flux after masking (mJy) |
| --- | ---: | ---: |
| S⁴G | 7.80–8.03 | 2.67–2.91 |
| NRAO LITTLE THINGS | 7.56–7.80 | 2.48–2.72 |

These ranges vary only the sky annulus. On the S⁴G mosaic, substituting the catalogue sky of 0.061046 MJy/sr gives a masked aperture flux of 3.19 mJy. A uniform sky shift of 0.001896 MJy/sr (the catalogued large-scale RMS) changes the integrated flux in this aperture by 0.96 mJy. Both the sky and source mask matter for conversion to mass. The finite set of reductions gives a sensitivity range, with no assigned probability or unique attribution for the catalogue discrepancy.

The S⁴G mask and mosaic share a grid. For transfer to the NRAO mosaic we used nearest-pixel mask labels on the declared TAN celestial projection. The S⁴G headers also retain SIP coefficients. A point-source check within 160 arcsec found 88 reciprocal matches within 6 arcsec, using peaks above 0.25 and below 15 MJy/sr and local background-subtracted centroids. The median positional offset was 0.019 arcsec with TAN and 0.35 arcsec when applying SIP, with 90th percentiles of 0.086 and 1.51 arcsec. The mask removes identified contaminants, and stellar population gradients and unresolved nonstellar emission remain additional uncertainties.

## Reproduction

The three public S⁴G files are UGC04426.phot.1.fits (P1), UGC04426.1.final_mask.fits (P2), and UGC04426.1fx2a_noclean_fin.dat (P3). Place them in the s4g subdirectory of the DDO 52 input directory alongside the existing NRAO image in its parent. Input hashes are in the [summary](summary.json). OUT is an empty directory. Use Python 3.11 or newer with NumPy, SciPy and Astropy.

~~~sh
python3 provenance/tools/ddo52_stellar_source.py /home/kjhan/BackUP/rar/data/littlethings/ddo52 "$OUT"
~~~
