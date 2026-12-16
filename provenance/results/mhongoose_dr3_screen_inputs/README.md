# MHONGOOSE DR3 inputs for an independent-galaxy imaging screen

The [public deep release](https://mhongoose.astron.nl/Public-Data-Release.html)
links to [DR3 moment products](https://drive.google.com/drive/folders/1DeC_ZmvrWQWeve_C8cuUDW3z0dVk_ShA).
We register all eleven targets listed there. The survey centre
and distance columns are from [de Blok et al. (2024), Table 1](https://www.aanda.org/articles/aa/pdf/2024/08/aa48297-23.pdf#page=5).
Use the directory ID J0310-39 for ESO 300-G016, whose label is
printed differently in the survey table. Coordinates establish
that identity. The register contains only r05_t00 corrected
integrated intensity, projected source labels, and primary beams
under data/mhongoose/dr3_r05. The first and second moments,
velocity profiles, and line cubes do not enter.

The geometrical screen carries over the WALLABY test of seven
radial triplets with 32 arcsec spacing. From the label closest
to the survey position, use the largest connected component of
positive corrected intensity inside the valid primary beam.
Estimate the projected axis ratio, position angle and intensity
centroid from the component. Repeat the opposing-ray support test at
the survey position, the intensity centroid and the unique S4G
counterpart within 120 arcsec where available. Apply axis-ratio
offsets of 0 and ±0.05 and position-angle offsets of 0 and ±5 degrees.
A geometry pass requires two deprojected beam widths per ring
gap and at least seven reflection-symmetric opposing pairs
including the major axis. These common rays must survive every
radius and trial geometry in that triplet. Beam and geometry
are evaluated on the delivered r05_t00 map.

An independent imaging candidate additionally needs a unique S4G
counterpart assigned to the same H I label, a survey centre within one
major beam of that label, and no match in the existing position
inventory within 120 arcsec. Flag the four DR3 targets already
used in the earlier MHONGOOSE W1/deep coverage or force studies.
The screen preserves coverage counts for old and new targets.
Passing selects a candidate for a stellar mass map and a velocity-blind
force comparison. It does not establish an acceleration match.

For the two candidates with the original 40, 72 and 104 arcsec
triplet, the subsequent photometry audit uses the [IC 1954](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/IC1954.html)
and [NGC 1672](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC1672.html)
3.6 micron files. The [checksum list](s4g.sha256) names the P1
mosaics, P2 masks and P3 fixed-ellipse tables. The [catalogue rows](photometry.csv)
contain the photometric centres, sky measurements, magnitudes and
outer isophotal shapes from IRSA TAP. The audit repeats the beam
and tracer check in the infrared as well as the H I geometry.

### NGC 1672 external projection check

Use the PHANGS–ALMA CO orientation of 134.3 degrees east of north
and inclination 42.6 degrees from [Leroy et al. (2021), Table 2](https://iopscience.iop.org/article/10.3847/1538-4365/ac17f3/pdf#page=17),
based on [Lang et al. (2020)](https://doi.org/10.3847/1538-4357/ab9953).
Keep the S4G and survey centres and the fixed 40/72/104 arcsec triplet.
Add the external geometry to the H I and infrared image axes.
Use the existing ±5 degree PA and ±0.05 axis-ratio trials.
For the external geometry also include the axis ratios at the
reported inclination limits of 42.6 ± 12.9 degrees.
Require the same two-beam spacing and at least seven common
opposing pairs, including the major axis. Intersect the ray masks
across all three families. This check uses published CO geometry
and the registered H I intensity products. The H I velocity statistic
and CO rotation speeds are withheld.

### Outer window beyond the measured NGC 1672 bar

Use the projected bar diameter of 144 arcsec from
[Eibensteiner et al. (2024)](https://www.aanda.org/articles/aa/pdf/2024/11/aa49944-24.pdf)
and projected bar PA 96 degrees from [Emsellem et al., Table C.1](https://www.aanda.org/10.1051/0004-6361/202660633/pdf#page=16).
With projected half-length 72 arcsec, transform the bar to the
plane of each registered geometry trial. Require the inner radius to
exceed the maximum deprojected bar half-length plus the maximum
deprojected H I ray FWHM. Use the innermost of the six previously
registered alternate triplets satisfying this geometric criterion.
Check the selected triplet against the original imaging screen and
evaluate the same common-ray coverage with the three geometry families.
The spacing remains 32 arcsec. This rule reduces direct bar overlap.
It does not constrain gas streaming outside the bar.

Check finite CO intensity and positive finite uncertainty on the matched
pairs using the native combined 12 m, 7 m and total-power PHANGS–ALMA
broad moment-zero and uncertainty maps. Record paired coverage on each
ring and over the full geometry set without reselecting radii. Missing
moment pixels carry no CO mass constraint. The archived map checksums
identify the files in the [CADC PHANGS–ALMA data release](https://www.phangs.org/data).
No H I or CO rotation data enter the screen.

### Independent CO coverage check

The [SEST CO(1–0) survey of Bajaja et al. (1995)](https://simbad.idia.ac.za/simbad/sim-ref?bibcode=1995A%26AS..114..147B&simbo=on)
includes NGC 1672 at 43 arcsec FWHM. The registered outer triplet
has 32 arcsec spacing and permits a ray FWHM of at most 16 arcsec
before the requirement of two beams per interval fails. The
43 arcsec angular beam fails even before deprojection. The SEST
survey could inform a model of broad molecular structure with its
beam included. Its beam cannot supply the registered resolved
molecular map. The listed CO data for NGC 1672 in
[ALMOND Table 2](https://academic.oup.com/view-large/399666385)
come from PHANGS–ALMA. ALMOND contributes HCN rather than another
CO map. The published
[nuclear ALMA CO(3–2) observation](https://www.aanda.org/articles/aa/pdf/2020/06/aa37092-19.pdf#page=6)
quantifies emission in a 10 by 10 arcsec aperture and supplies
no measurement at the outer rings.

The checked sources therefore do not replace the missing resolved
CO constraints at 152 and 184 arcsec. Keep the fixed apertures and
the kinematic holdout intact. An alternative would be to propagate
a physically justified bound on molecular mass outside the map
through both force solvers. An unobserved CO pixel is not a
non-detection and supplies no local intensity upper limit.
