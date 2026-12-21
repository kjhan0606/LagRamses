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

## Density changes and acceleration convergence at z = 99

[Grammar 1801169](results/peak_source_compression_1801169/summary.json)
reproduced both parent analyses and checked 12,608,216 additional fine
particle candidates in a guarded rectangle. In the seven central
parent cells, no newly included raw L14 particle contributed to the
sampled mass. The signed change in CDM density correlates with the
change in gravitational compression at r = 0.9889 over 3,584 octets.
Gas alone gives r = 0.1831. Adding gas and CDM gives r = 0.9942,
with a slope of 1.087 in density-contrast units. The centred rms
changes are 0.00589 for CDM, 0.000688 for gas and 0.00655 for the
measured compression. These are spatial descriptors of one realization.

The raw-source comparison breaks down at the old edge. Extra fine
particles in the expanded geometry contribute to 1,286 of 2,349
edge octets. The correlation of total raw density with compression
in this band is 0.166 for the sphere and 0.997 for the ellipsoid;
their signed changes have r = −0.012. The old reconstruction omits
buffer and coarse particles that can contribute at this boundary.
It cannot diagnose the native Poisson residual there.

A high central correlation characterizes the trace of the local
force gradient. To relate that result to the quoted 5.53% change
in the eight relative acceleration vectors, project those vectors
onto isotropic expansion or compression, symmetric traceless shear
and the antisymmetric part of the linear gradient. Keep the
remaining dependence on position in a fourth term. [The projection](tools/peak_zoom_shear.py)
checks the sum of squared amplitudes for every octet.

[Grammar 1801190](results/peak_zoom_shear_1801190/summary.json)
reproduced the original rms force differences and the mean and variance
of the compression change. The table partitions the **mean square**
of the relative acceleration change over the eight cell centres.
Each row sums to unity before rounding.

| Region | Isotropic | Symmetric traceless shear | Antisymmetric | Remaining spatial variation |
|---|---:|---:|---:|---:|
| Seven central parents | 27.89% | 60.63% | 1.20% | 10.29% |
| Interior | 28.72% | 60.21% | 1.19% | 9.88% |
| Old edge | 17.39% | 46.42% | 10.12% | 26.07% |

The strong central density correlation applies to the isotropic part.
The largest part is shear. Poisson gravity couples the shear to the
surrounding mass distribution, so local density alone cannot assign
its origin. The antisymmetric estimate uses differences across a finite
octet and does not identify physical vorticity. These measurements
provide an initial force uncertainty from changing the zoom geometry
and its input fields together. They do not measure a rotation curve.
