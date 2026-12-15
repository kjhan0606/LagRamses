# Baryonic acceleration matching and an external dwarf sample

**Follow-up on 15 December 2026.** The original sample screen below
predates the [16-galaxy coordinate comparison](../mhongoose_centres_1752132/README.md).
The [NGC 1744 maps](../ngc1744_sky_1751511/README.md),
[two ESO sources](../eso_pair_sources_1751832/README.md), and
[NGC 7424](../mhongoose_ngc7424_1752108/README.md) now have measured
coverage and force calculations. None passed the original opposing-ray
selection. Retain the original statements about missing data as a
record of the survey stage.

All 26 remaining SPARC candidates appear by name in the project's earlier 99-galaxy RAR population fit (Grammar 1266796). We removed UGCA 442 from the 27-galaxy planning pool after its [rotation-curve audit](../ugca442_kinematics_20261203/README.md). These 26 galaxies can support internal tests of a new local statistic. An independent test on galaxies outside that development sample requires additional targets. The earlier selection already used SPARC velocity errors divided by speeds. The present calculation uses its saved membership and selects only radius, gas, disc and bulge columns from the rotation-model archive. [Original forecast](../sparc_feature_power_20261203/README.md) · [SPARC catalogue](https://astroweb.case.edu/SPARC/)

## Support at similar baryonic acceleration

At the middle radius of each previously selected triplet we calculated the inward Newtonian baryonic acceleration and the signed gas contribution divided by the total baryonic acceleration. The calculation uses the SPARC signed squared component speeds, disc mass-to-light ratios of 0.3, 0.5 and 0.7, and a fixed bulge ratio of 0.7. We counted unordered pairs of distinct galaxies with a gas force fraction difference of at least 0.50 subject to three tolerances on the log acceleration difference. These exploratory thresholds evaluate the available range of baryonic structure in this sample. They describe the middle ring only. The match does not control the full three-ring acceleration profile, angular resolution, environment or halo population.

| Maximum acceleration gap (dex) | Pairs at disc M/L 0.5 | Pairs passing at all three common M/L values | Pairs passing all nine independent M/L combinations |
| ---: | ---: | ---: | ---: |
| 0.10 | 1 | 0 | 0 |
| 0.15 | 3 | 0 | 0 |
| 0.20 | 6 | 1 | 0 |

The only 0.10-dex nominal match is DDO 168 at 2.47 kpc with UGC 7261 at 4.76 kpc. Their baryonic accelerations are 8.62 and 8.89 × 10⁻¹² m s⁻² and their gas fractions are 0.779 and 0.255. At a common M/L of 0.3 the acceleration gap increases to 0.1001 dex (approximately 0.10) and the fraction difference falls to 0.492. At 0.7 the gap is about 0.090 dex and the fraction difference is 0.520. Gas-rich versus star-rich comparisons at fixed acceleration thus depend on the precision of the stellar mass calibration and on the chosen pair criteria. Multiple pairs can share a galaxy. The table counts opportunities for comparison and supplies no measure of gravity-model preference. [Galaxy-level values and all pair identities](summary.json)

## Independent coverage from LITTLE THINGS

We matched the J2000 positions of 41 objects in the Hunter et al. VizieR table against all 175 entries in the Lelli et al. table. A two-arcminute search recovers ten overlaps. The largest matched separation is 0.60 arcmin and the nearest unmatched object is 26.52 arcmin from SPARC. Examples of catalogue aliases are DDO 87 (UGC 5918), DDO 126 (UGC 7559), and WLM (UGCA 444). The scope is the 41-row Hunter catalogue. The [coordinate file](centres.csv) contains only the catalogue label, name, and VizieR J2000 coordinates in degrees. [Lelli catalogue and coordinate metadata](https://doi.org/10.26093/cds/vizier.51520157) · [Hunter catalogue and coordinate metadata](https://doi.org/10.26093/cds/vizier.51440134)

Among the 31 external objects, ten have named radial tables in the Iorio et al. data release. They are CVn I dwA, DDO 47, DDO 52, DDO 53, DDO 101, DDO 133, DDO 210, DDO 216, NGC 1569, and UGC 8508. DDO 216 has two reductions and counts as one galaxy. We read only ring coordinates and mean inclination from each principal table. The 31 and ten count sources available for follow-up. Independence from SPARC does not establish kinematic quality or an adequate sample size. [Iorio et al.](https://doi.org/10.1093/mnras/stw3285)

## DDO 52 source maps

We prioritized DDO 52 for input preparation because the 12 published rings at 9–108 arcsec (0.45–5.39 kpc) extend past 5 kpc and the fitted mean inclination is 55.1°. Of the ten external galaxies it has the largest tabulated maximum radius. NRAO supplies two VLA integrated-intensity maps and a Spitzer IRAC channel 1 image. We extracted the signed H I emission and infrared median brightness in annuli centred on the published ring radii. We used the Table 2 centre (08h28m28.5s, +41°51′21″), a fixed PA of 6.5°, and distance 10.3 Mpc. Annulus edges lie halfway between adjacent centres with the same half-spacing at the ends. The H I mass uses the optically thin conversion for hydrogen, 235600 times distance squared in Mpc times flux in Jy km/s. Beam areas come from the AIPS CLEAN history and pixel areas from the celestial WCS. [NRAO DDO 52 data](https://science.nrao.edu/science/surveys/littlethings/data/d52.html) · [VLA map archive](https://bulk.cv.nrao.edu/littlethings/ddo52/HI/) · [Iorio et al. Table 2](https://doi.org/10.1093/mnras/stw3285)

| VLA map | Beam FWHM (arcsec) | Full-map signed flux (Jy km/s) | H I mass (10⁸ solar masses) |
| --- | ---: | ---: | ---: |
| Natural | 11.76 × 7.15 | 10.09 | 2.52 |
| Robust | 6.83 × 5.19 | 10.74 | 2.69 |

The higher-resolution map gives 6.5% greater total flux. The stored profiles preserve both reductions. Finite-pixel area describes footprint coverage and includes zero-valued radio pixels in the released maps. The IRAC medians retain sky and foreground uncertainties. Stellar masking and sky subtraction, a check on the gas profile and helium normalization, and propagation of geometry and beam effects are still needed for a mass model. The archive supplies kinematics for eventual scoring. All numbers reported here concern the baryonic inputs, source geometry, and selection. DDO 52 remains available for a prospective radial-feature prediction if the model parameters, chosen radii, and scoring rule are fixed before inspecting its measured local contrast. [Profiles](ddo52_rings.csv) · [Map metadata and checksums](ddo52_maps.json)

The [DDO 52 stellar photometry](../ddo52_stellar_source_20261203/README.md) supplies a masked estimate of the radial light distribution, an outer continuation, and measured sensitivity to the aperture and sky.

## Reproduction

Use Python 3.11 or newer with NumPy, SciPy, and Astropy. ROOT is the RAR project root, OUT an existing empty directory. The coordinate inputs are the Name, _RAJ2000 and _DEJ2000 columns of VizieR tables J/AJ/152/157/table1 and J/AJ/144/134/galaxies. The archived Iorio data are under data/littlethings/iorio2017 and the three DDO 52 maps under data/littlethings/ddo52. Reproduce the products from the LagRamses checkout with

~~~sh
python3 provenance/tools/rar_feature_sample.py "$ROOT" "$OUT/summary.json"
python3 provenance/tools/ddo52_baryon_inputs.py "$ROOT/data/littlethings" "$OUT"
~~~

## Beam spacing among the ten Iorio galaxies outside the SPARC match

We counted all distinct three-ring combinations with every radius above 1 kpc. For each neighbouring pair we compared its angular spacing with one and two times the conservative upper bound on the beam width in the disc plane, Bmaj / cos(i). The inputs are the major-axis FWHM of the cube actually used for the velocity fit, the published mean inclination, and the first two columns (angular and physical radii) of each released table. The table gives a spatial-resolution diagnostic at a common radius cut. Rings can still have correlated velocity errors.

| Galaxy | Rings above 1 kpc | Disc-plane beam upper bound (arcsec) | Triplets at one width | Triplets at two widths |
| --- | ---: | ---: | ---: | ---: |
| CVn I dwA | 4 | 16.68 | 0 | 0 |
| DDO 47 | 12 | 20.27 | 120 | 56 |
| DDO 52 | 10 | 20.62 | 20 | 0 |
| DDO 53 | 1 | 7.89 | 0 | 0 |
| DDO 101 | 5 | 13.60 | 0 | 0 |
| DDO 133 | 10 | 15.93 | 56 | 20 |
| DDO 210 | 0 | 36.82 | 0 | 0 |
| DDO 216 | 1 | 47.37 | 0 | 0 |
| NGC 1569 | 6 | 42.23 | 0 | 0 |
| UGC 8508 | 4 | 41.99 | 0 | 0 |

The [DDO 47 outer-disc screen](../ddo133_public_inputs/README.md) leaves one two-width triplet after excluding radii below 120 arcsec, and none with an additional beam-width buffer. The [DDO 133 bar screen](../ddo133_baryons_1674140/README.md) leaves no two-width triplet outside the measured stellar bar. Together the results show the limited radial coverage for this particular three-ring strategy in the Iorio sample. The two-width diagnostic neither sets a general exclusion threshold nor changes the registered DDO 52 comparison. No speed or velocity error columns were used for the screen. [Iorio et al., cube beam and inclination tables](https://arxiv.org/html/1611.03865#S2.T1)

## MHONGOOSE follow-up candidates

The public MeerKAT deep release lists H I cubes and primary-beam-corrected moment-zero maps at multiple resolutions. The survey reaches approximately 7 arcsec in its highest-resolution configuration. We compared three objects from the recent MHONGOOSE H I radial-profile sample with all 175 archived SPARC coordinates. Each has an IRSA S⁴G landing page. The nearest SPARC separations for NGC 1744, ESO 300-G014, and ESO 302-G014 are 1641.59, 980.17, and 1102.19 arcmin, respectively. ESO 444-G084 matches the SPARC object at 0.103 arcmin and remains a development target. [Release](https://mhongoose.astron.nl/Public-Data-Release.html) · [Survey coordinates](https://arxiv.org/html/2404.01774#S2.T1) · [SPARC coordinates](centres.csv)

NGC 1744 (J0459-26) is the first candidate for a source-data check. The published deep H I radial-profile analysis retained all azimuthal sectors for NGC 1744. The study excluded sectors for ESO 300-G014 and ESO 302-G014. NGC 1744 has an adopted distance of 9.3 Mpc and an H I inclination of 62 degrees in the deep profile analysis. At the nominal 7-arcsec survey resolution the conservative disc-plane beam bound would be about 0.67 kpc at that distance and inclination. The actual beam and usable radial extent require measurement from the target cube and map. The published radial profile does not establish the number of resolved rings in a new circular-speed fit. [Deep-sample geometry and azimuth masks](https://arxiv.org/html/2606.18104#S3)

The fixed-ellipse S⁴G 3.6 micron photometry for NGC 1744 has been retrieved and verified. The P3 table extends to 342 arcsec and includes valid isophotes with intensity at least three times the tabulated sky term out to 216 arcsec. That ratio gauges the sky term and is not a joint photometric uncertainty. The profile is stored as `data/mhongoose/ngc1744/NGC1744.1fx2a_noclean_fin.dat` with SHA-256 `15702774339870caca3308c5803503939ac063bfd5a89ee5dc1a49e0f777c9e4`. We have yet to retrieve the corresponding H I maps and check the beam and extent. The candidate screen used coordinates, photometry, and published geometry and azimuth masks without reading a resolved rotation curve. [NGC 1744 S⁴G P3 profile](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC1744/P3/NGC1744.1fx2a_noclean_fin.dat)
