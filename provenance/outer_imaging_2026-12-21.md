# A search for outer radii with similar baryonic accelerations

No pair in the four galaxies modelled here meets 0.03 dex with one
set of mass normalizations across the tested orientations and grids.
This is a selection result. It does not discriminate between gravity
models. Five more galaxies still need distances. The fixed three-ring
tests and their decisions are unchanged.

![Best outer acceleration matches](results/rar_outer_bounds_1798790/limits.png)

[Figure PDF](results/rar_outer_bounds_1798790/limits.pdf) ·
[Per-galaxy limits](results/rar_outer_bounds_1798790/limits.csv) ·
[All eligible pairs](results/rar_outer_bounds_1798790/feasible.csv)

## Coverage before modelling

[Grammar 1798718](results/rar_outer_images_1798718/overview.csv) used
the [registered two-radius test](outer_imaging_plan_2026-12-21.md).
It recovered the count of common opposing ray pairs and major-axis
coverage in all 231 earlier three-radius windows. It then checked
the [11 MHONGOOSE DR3](results/mhongoose_dr3_screen_inputs/README.md)
and [22 WALLABY DR2](results/wallaby_dr2_mom0_inputs/README.md) integrated
intensity images. These selected galaxies do not define a complete
population. No spectral cubes, measured rotation profiles or resolved
velocity fields entered this search.

The [pairs](results/rar_outer_images_1798718/pairs.csv) need at least
seven reflection-symmetric opposing ray pairs about the major axis,
including that axis. We intersect the masks across the survey and
stellar centres, H I centroid where registered, shifts of ±0.05 in
axis ratio and ±5° in position angle. We move each radius by ±4 arcsec
for the coverage check. Nominal centres must be separated by at least
twice the largest beam width along the rays. The physical cuts are
R₁ > 7 kpc and R₂ − R₁ ≥ 2 kpc. A mask pass does not establish a
signal-to-noise ratio or a circular orbit.

In MHONGOOSE, NGC 289 has prior exposure. We exclude it. IC 1954
requires at least 12.89 Mpc at the sampled stable radii, compared with
the adopted 12.8 Mpc. This small difference depends on the sampling
and distance. NGC 1672 and ESO 362-G011 pass. We use the
[bar buffer](results/mhongoose_ngc1672_outer_1766068/README.md)
in NGC 1672 and keep R₁ above 117.062 arcsec.

Seven WALLABY targets have stable angular coverage. We examined
[the NED-D list](https://ned.ipac.caltech.edu/Library/Distances/)
by catalogue name. We recorded type II supernova and ring-diameter
distances separately. A Tully–Fisher estimate would depend on the
rotation information we want to test. The [distance checks](results/rar_outer_walls_1798776/distances.csv)
use D times 10 to the power −σμ/5 for the lower distance and the
smallest tabulated distance for the fiducial mass model. Three values
for NGC 5105 refer to **one** supernova, SN 2007W. NGC 4897 has only
a weak ring-diameter constraint in this selection. We use it for
sensitivity only. UGC 08053, NGC 4765, NGC 4713, UGC 08155 and
NGC 5054 remain undecided. This limited query cannot rule out other
distances or alternative names.

## Mass maps and numerical checks

[Grammar 1798742](results/rar_outer_mass_1798742/counts.csv)
used H I and infrared orientations for both MHONGOOSE galaxies
and the PHANGS orientation for NGC 1672. We repeated the angular
coverage check including those orientations. For the gravity calculation
we used the photometric centre and the nominal orientation of each
frame. The projected beam cut uses the perturbed orientations. We
kept all signs of the component forces. For NGC 1672 the measured
CO map contributes where available. It does not constrain molecular
gas beyond its footprint. For ESO 362-G011 and the WALLABY galaxies
there is no molecular layer in this calculation.

[Grammar 1798776](results/rar_outer_walls_1798776/scans.csv) used
the same H I and infrared tests on [NGC 5105](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC5105.html)
and [NGC 4897](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC4897.html).
We integrated the largest connected positive H I component. We used
2.12 times the intensity in Jy Hz per beam divided by the Gaussian
beam area in square arcsec for H I surface density in solar masses
per square pc at zero redshift. We included helium. This screening
approximation omits the survey flux and redshift corrections. The
[photometric check](results/rar_outer_walls_1798776/stellar.csv)
compares the reconstructed flux with the raw S⁴G aperture. We
normalized the stellar mass to the corrected aperture flux. The
finite aperture can miss outer light. We used a 3.6 μm mass-to-light
ratio of 0.5 in solar units.

The [Newtonian calculation](tools/rar_outer_mass.py) deposits the mass
on a periodic grid. We sum the vertical Fourier modes of the discrete
Poisson Green function for exponential heights of 0.30 kpc for stars
and 0.20 kpc for gas, averaging the central two planes. A spline
in the logarithm of the in-plane eigenvalue agrees with direct sums
at the check points to relative tolerance 10⁻¹⁰. The directional
averages at 120, 152 and 184 arcsec reproduce the earlier [three-dimensional
NGC 1672 calculations](results/ngc1672_outer_summary_1775523/README.md)
in all three orientations to relative tolerance 10⁻⁸. We use 512
azimuths for the final full-ring means. The four combinations of mesh
size and box length are 384/192, 768/192, 1152/288 and 1536/192
with lengths in kpc. These checks concern the baryonic Newtonian
field. They give no accuracy estimate for QUMOND on an adaptive mesh.

## Is there even one common choice of masses?

[Grammar 1798790](results/rar_outer_bounds_1798790/) tested all 620
pairs left by the joint coverage and distance checks. The [optimizer](tools/rar_outer_bounds.py)
varies stellar M/L from 0.3 to 0.7 in solar units, H I including
helium from 0.8 to 1.2 times its measured normalization and the
measured CO contribution from 0.5 to 2 times nominal where available.
It keeps the same parameters at both radii, on every grid, and in
all orientations for a given pair. Different pairs may use different
parameters. Only the most favourable pair enters each column below.
The reported radii minimize the common-fit column.

| Galaxy | Pairs | Radii (arcsec) | Any one setup | Common mass fit | Fixed masses |
|---|---:|---:|---:|---:|---:|
| NGC 1672 | 561 | 248, 280 | 0.02957 | 0.08531 | 0.10223 |
| ESO 362-G011 | 55 | 132, 196 | 0.22206 | 0.24563 | 0.28641 |
| NGC 5105 | 1 | 40, 68 | 0.13293 | 0.14332 | 0.22361 |
| NGC 4897 | 3 | 48, 76 | 0.22418 | 0.22866 | 0.26778 |

All differences are absolute log₁₀ ratios in dex. The grey symbols
allow any one setup and any allowed masses. The green diamonds show
the smallest achievable worst difference across setups. The red
squares give the worst difference at nominal masses for the best pair
at those masses. In NGC 1672, only 204 and 236 arcsec can pass for
any single setup. That pair has a lower bound of 0.11073 dex when
every setup must pass. The most favourable common fit moves to 248
and 280 arcsec, still above 0.03 dex.

For positive total accelerations the limit L requires both
g₁ ≤ 10^L g₂ and g₂ ≤ 10^L g₁. Each inequality is linear in the
component weights. We verified positivity over the box by checking
the vertices. A ratio of these linear forms attains its extrema at
vertices, so the minimum absolute log ratio for one setup follows
from the two extreme ratios and whether they bracket unity. The
largest such minimum is a lower bound on the common fit. We discard
a pair from the optimization only when that bound exceeds both
the threshold and an achieved upper bound. Otherwise a linear
feasibility test and bisection give the best common fit. The final
upper and lower bounds differ by less than 0.00002 dex per galaxy.

We therefore leave the velocities closed for this test. These
results are conditional on the mass maps, distance conventions,
radial grid and finite set of orientation models. They do not exclude
a different test of the rotation curves or a match outside the sample.

## Additional inputs

[Checksums](outer_walls_sources_2026-12-21.sha256) are relative to
the RAR data directory. The [NED-D CSV](https://ned.ipac.caltech.edu/Archive/Distances/NED30.5.1-D-17.1.2-20200415.csv)
has internal version 17.1.0. This research used the NASA/IPAC
Extragalactic Database, operated by Caltech under contract with NASA.
The IRSA S⁴G galaxy pages linked above supply the 3.6 μm mosaic,
mask and fixed-ellipse profile in P1, P2 and P3. The [IRSA TAP](https://irsa.ipac.caltech.edu/TAP/sync)
query for the two photometry rows was

```sql
SELECT object,ra,dec,sky1,ssky1,esky1,mag1,sma1_25p5,pa1_25p5,ellip1_25p5
FROM s4gcat WHERE object IN ('NGC5105','NGC4897')
```
