# Initial covariance from the signed transfer tables

Grammar 1774343 summed the discrete 256³ lattice of the 100 Mpc/h box.
Zero and Nyquist modes are excluded. For density the covariance weight
is k^ns times the product of baryon transfers. For velocity the summed
gradient factors give k^(ns−2) times the product of velocity transfers.
The autocovariances use the corresponding squares. For each aperture
we also multiply by 1−|W|², with W the Fourier transform of its normalized
discrete volume weights. This subtracts the local mean in expectation
for uniformly placed apertures. The normalized result is a ratio of
expected moments, distinct from the median of local ratios or a prediction
conditioned on peak selection.

| Velocity | All modes | Wavelengths ≤25 Mpc/h | Long fraction of Q variance | Long fraction of LCDM variance |
| --- | ---: | ---: | ---: | ---: |
| Whole box | 0.5755 | −0.1815 | 99.93% | 75.83% |
| Radius 1.5625 Mpc/h | 0.1410 | −0.0736 | 99.27% | 9.43% |
| Radius 3.125 Mpc/h | 0.1863 | −0.0992 | 99.30% | 16.31% |

The negative filtered covariance follows directly from these signed input
tables. As a diagnostic only, replacing the transfers by their absolute
values gives +0.5258 in the filtered full box. The observed sign change
therefore does not require a reversal during gravitational evolution.
The result is conditional on the adopted GR seed and finite box and
does not validate the transfer prescription for relativistic MOND.

Use a common large parent for future zoom regions. Report sensitivity
to missing long waves separately from spatial resolution. No result here
establishes that 100 Mpc/h is sufficient. A larger parent and a common
short-mode realization are needed to test that proposition.
