# Wavelength dependence of the mean Newtonian gas field

At z ≃ 9 the [parent comparison](peak_force_regions_2026-12-21.md)
identified 11,137 positions with inward Newtonian gas projections
that agree within 0.03 dex at two radii. We held these positions
fixed. The separate z ≃ 49 catalogue contains 767 positions.

Grammar jobs [1800769](results/peak_force_waves_1800769/summary.json)
and [1800770](results/peak_force_waves_1800770/summary.json) read
the saved parent gas fields. We used the discrete Newtonian Poisson
operator and the original periodic spherical averaging kernels.
We applied a high-pass filter to the vector acceleration before
taking its norm. With box width L = 100 comoving Mpc/h, removing
all modes with |k| ≤ 2πn/L excludes wavelengths ≥ L/n. At n = 1
this removes the three fundamental axis modes and their conjugates.
Parseval's identity reproduced the volume-averaged squared field to
relative tolerance 10⁻¹² at every cutoff. Both unfiltered catalogues
reproduced their archived log ratios to absolute tolerance 10⁻⁹.

R is the ratio of the norms obtained from the evolved QUMOND and
ΛCDM gas densities, each evaluated with Newtonian gravity. Entries
give the median R for the two apertures of radii 2 and 4 parent
cells. The last column counts late sites with R > 1 at both radii.

| Wavelengths removed (comoving Mpc/h) | z ≃ 49 | z ≃ 9 | Late count out of 11,137 |
|---|---|---|---:|
| None | 0.322, 0.322 | 5.710, 5.874 | 11,137 |
| ≥ 100 | 0.238, 0.237 | 3.671, 3.808 | 10,947 |
| ≥ 50 | 0.179, 0.184 | 2.959, 3.109 | 10,412 |
| ≥ 25 | 0.059, 0.062 | 1.491, 1.628 | 7,653 |
| ≥ 12.5 | 0.016, 0.018 | 0.868, 1.012 | 4,819 |

The fundamental modes account for 71.7% of the late volume-averaged
squared acceleration for the smaller aperture in the QUMOND gas
and 29.5% in the ΛCDM gas. Wavelengths ≥ 25 comoving Mpc/h account
for 96.0% and 74.8%, respectively. These fractions use the whole
box. The medians above use the originally selected locations.

Long waves in this realization contribute substantially to the
difference between the two gas fields. Filtering at the analysis
epoch preserves the previous gravitational and hydrodynamic
evolution. A change in the initial phases or the box size requires
a new simulation. This comparison measures the scale dependence
of the Newtonian environment sampled by the zoom regions. A link to
RAR scatter requires resolved rotation curves across galaxies.
