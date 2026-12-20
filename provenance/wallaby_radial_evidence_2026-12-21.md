# Why can a halo mimic QUMOND in WALLABY J124531−003203?

We used the [halo omission experiment](wallaby_halo_omission_2026-12-21.md)
to separate radial information from sensitivity to the stellar mass map.
The mock galaxy combines the measured baryon distribution with the
spherical dark matter profile of FIRE-2 m11e. We did not open any
observed velocity data. This hybrid has no self-consistent halo response.
J124531 is a candidate satellite. The models omit tides, host gravity
and the QUMOND external field.

## Circular speed and acceleration

[Grammar 1797007](results/rar_p2_firerings_1797007/profile.csv) used the
constant star formation prior and a constant stellar surface density
within each annulus. The table gives medians on the fine grid before
pressure corrections. Speeds are in km/s. The last column gives the
median paired log10 ratio of radial accelerations at fixed baryon
distribution. Each pair uses the same distance.

| Radius in beam widths | kpc | Baryons alone | QUMOND | NFW | m11i | m11e | log10(gQ/ge) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 1.06 | 20.66 | 33.30 | 41.30 | 25.75 | 33.07 | +0.0061 |
| 1.5 | 3.18 | 39.92 | 68.83 | 67.80 | 54.47 | 69.80 | −0.0120 |
| 2.5 | 5.30 | 39.32 | 77.90 | 74.88 | 62.07 | 81.16 | −0.0356 |

![Paired circular speed differences](results/rar_p2_firecurve_1797038/comparison.png)

Lines show median paired differences from the m11e hybrid. Shading
marks the 16th to 84th percentiles for QUMOND. The beam FWHM is
30.13 arcsec. The sharp peak at one beam coincides with an imposed
stellar density step. Its amplitude falls from 7.25 to 5.96 km/s
when we redistribute the same stellar mass continuously within each
annulus. The broader excess survives.

## Which radii matter?

We kept the 100 pc linear continuation of the streaming speed, the
beam response and the noise covariance. Of 1,745 eligible draws, 428
belong to the test set. Each of 16 noise trials uses these same draws.
We call a ratio of predictive densities of at least ten in favour of
QUMOND a strong preference. The restricted alternative gives equal
weight to NFW and m11i. A preference for QUMOND on an m11e mock
counts as a false selection.

[Grammar 1797013](results/rar_p2_fireloc_1797013/attribution.csv)
averaged the change in the log ratio over all orders of adding annuli
(Shapley values). For extracted spectra we used each subset's covariance.
For emission radii we substituted the m11e streaming speed outside the
chosen bands in every model at its own parameters before projection.
These mixed curves are diagnostic constructs. The sum of the projected
bands reproduced the original spectra to within 6 × 10⁻¹⁴ in absolute
units. Both decompositions recover the mean log ratio of 5.545.

| Radius in beam widths | Extracted spectra, nats | Intrinsic emission, nats |
|---|---:|---:|
| 0–1 | 2.110 | 2.496 |
| 1–2 | 1.189 | 0.009 |
| 2–3 | 2.246 | 2.460 |
| 3–4.74 | outside aperture | 0.580 |

The inner and outer extraction annuli together produce a
[false selection rate](results/rar_p2_fireloc_1797013/rates.csv)
of 76.97%, compared with 21.50% and 0.03% separately. The full rate is
85.51%. Beam convolution mixes emission radii. A small mean increment
does not imply that removing a band has little effect.

## Dependence on stellar photometry and the halo library

[Grammar 1797020](results/rar_p2_firestar_1797020/changes.csv) repeated
the isolated 3D QUMOND calculation on 256³ and 512³ grids across 32
beam widths. We fixed the gas distribution and scale height. We used
slopes of the cumulative stellar mass against squared radius to join
quadratic surface densities in squared radius. We adjusted each middle
Bernstein coefficient to preserve the mass in one of five annuli,
using either the discrete grid sum or the continuous area integral.
Both are illustrative profiles. At half a beam the discrete version
increases the baryonic Newtonian acceleration by 47% and the QUMOND
acceleration by 36% on the fine grid. These are static field tests.
They do not validate AMR boundary forces.

[Grammar 1797024](results/rar_p2_firelight_1797024/rates.csv) compared
the two stellar prescriptions in mock spectra. [Grammar 1797038](results/rar_p2_firecurve_1797038/summary.csv)
also averaged their predictive densities with equal weights within
each gravity model. The expanded alternative gives NFW, m11i and m11e
weights of 0.50, 0.25 and 0.25. Each cell lists the percentage of m11e
mocks that falsely favour QUMOND followed by the percentage of QUMOND
mocks that correctly favour it.

| Injected stellar profile | Fit | Restricted | Expanded |
|---|---|---:|---:|
| Constant | Matched | 85.51 / 73.70 | 4.16 / 43.63 |
| Continuous, grid sum | Matched | 75.09 / 54.80 | 2.16 / 33.70 |
| Continuous, area integral | Matched | 75.54 / 54.60 | 2.18 / 33.44 |
| Constant | Average | 86.33 / 77.13 | 2.63 / 37.25 |
| Continuous, grid sum | Average | 65.83 / 41.62 | 3.13 / 27.03 |
| Continuous, area integral | Average | 65.49 / 40.90 | 2.98 / 26.26 |

The two mass conventions agree closely. Grid resolution still matters.
On the coarser mesh the matched continuous grid case gives 79.41%
false selections with the restricted library. Averaging over stellar
profiles cannot compensate for an omitted halo. Adding the generating
halo is an optimistic control and reduces sensitivity to QUMOND.
These rates describe one geometry and repeated synthetic draws.
They cannot establish a population error rate. Before interpreting
observed spectra, test the procedure on independent galaxies with
native gas motions and independently constrained stellar profiles.
