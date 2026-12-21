# Initial ΛCDM mass density and force variations at the same positions

[The force comparison](peak_octet_contrast_2026-12-21.md) found a
5.53% change in relative accelerations across the central L14 octets
when the zoom region grew. [The displacement comparison](peak_ellipsoid_cdm_2026-12-21.md)
found a 7.45% change in the density variation of the common CDM
particles over all fine cells in the same central volume. Those
numbers have different denominators and do not establish spatial
association.

[Measure the signed changes](tools/peak_source_compression.py) on
the 17,568 force octets at z = 99. Deposit the original fine particle
cohort at its position in each realization. In the larger geometry
also include every additional raw L14 particle whose cloud can
reach the sampled rectangle. Bound the search by the largest
displacement anywhere in each expanded GRAFIC component, plus two
cells to cover rounding and the cloud stencil. This includes
newly resolved sites but excludes RAMSES buffer particles added
at initialization and coarser particle classes. Add the measured
gas density with the baryon fraction of the ΛCDM run.

Use the mean density of each octet. From the saved acceleration
components estimate compression by differencing opposite faces of
the octet and summing over the three axes. Express it in contrast
units by dividing the negative divergence by 4πG times the cosmic
mean matter density at the initial epoch. This estimator uses cell
centres. The discrete Poisson equation at an individual mesh cell
uses a different stencil. Report the signed Pearson correlation
of density change with compression change across the octets, a
least-squares slope with a fitted intercept, and the centred rms
of each quantity. Examine the old edge and central region separately.
The trace measures local compression. It does not determine the
tidal shear or assign a causal fraction of the full vector force.
