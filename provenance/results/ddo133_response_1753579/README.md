# Stellar mass and angular resolution in DDO 133

Grammar job 1753579 ran at [revision c18cb98](https://github.com/kjhan0606/LagRamses/tree/c18cb98d0cd588dc5bfa5827daea6cd27aa49682)
using [the synthetic speeds](../ddo133_velocity_1753559/README.md).
The analysis retained the [exploratory triplet](../ddo133_mass_design/README.md)
at 110, 143, and 165 arcsec. The [baseline check](products/baseline.csv)
reproduced all 3,648 earlier outer bends at M/L 0.5 and 64 force
azimuths within 3.1e-15 dex. No observed velocities entered the test.

## Signed bend at the selected triplet

At a given radius the primary proxy uses the azimuthal mean of
the inward force. After projection, the apparent acceleration is
the square of the fitted first cosine coefficient divided by radius.
The bend is the middle log acceleration minus the interpolant in
log radius. A positive difference means a larger signed bend in
QUMOND. The sign alone gives no ordering of circular speeds.

Each entry below gives the smallest QUMOND minus halo bend in dex
among 144 matched pairs on the fine grid for the natural beam.
The halo assignment varies with stellar mass. The two columns on
the right use a separate proxy based on local radial forces in
the original frame. Full ranges appear in [matched.csv](products/matched.csv).
The [figure](products/ddo133_beam.pdf) spans all three meshes for
the mean force prescription.

| M/L | Mean NFW | Mean DC14 | Local NFW | Local DC14 |
| --- | ---: | ---: | ---: | ---: |
| 0.3 | 0.008401 | 0.003673 | 0.001527 | −0.002899 |
| 0.5 | 0.007369 | 0.003181 | 0.001959 | −0.001972 |
| 0.7 | 0.006598 | 0.002939 | 0.002311 | −0.001529 |

For the natural beam and matched sources the minimum signed
differences across all meshes and M/L values were 0.006409 dex for
NFW and 0.002750 dex for DC14. Holding the halo assignment at M/L
0.5 reduced the minima to 0.006243 and 0.002435 dex. With the
difference of beam covariances as the smoothing kernel and a new
halo assignment at each M/L, the minima were 0.006652 and 0.003092 dex.

For the mean force with the natural beam and reassigned haloes,
halving the cell width changed the signed difference at the
selected triplet by up to 0.001087 dex. Doubling the box size
at fixed cell width changed the difference by up to 0.000076 dex.
On the fine mesh, changing the radial step from 0.5 to 1 arcsec
changed the difference by up to 0.0000061 dex. The [checks](products/changes.csv)
give sensitivity to finite changes and supply no upper bound on
the remaining numerical error.

## Independent choices

[choices.csv](products/choices.csv) permits equal baryonic inputs
(matched), different M/L at fixed source and geometry (mass_only),
different source or geometry at the same M/L (maps_only), or
independent choices of both (free). Source IDs index [sources.csv](products/sources.csv).
The halo offset index runs from 0 to 8 within each family in
the order of profiles.csv in the velocity archive. Each choice of
metric has a separate minimization. The joint distance minimizes
the largest absolute difference across all four outer triplets for
a single pair. The percentages follow the [ideal precision model](../ddo133_precision_1753249/README.md)
with independent errors in log speed. Overlapping beams can
correlate the errors.

On the fine grid with the natural beam and reassigned haloes,
varying M/L independently while sharing the remaining inputs gave
positive minima of 0.006363 and 0.001614 dex for NFW and DC14.
Allowing fully independent choices gave negative minima of
−0.001712 and −0.009742 dex. Fixing the centre to the Iorio
coordinates restored a positive minimum of 0.002835 dex for NFW.
The DC14 minimum remained negative at −0.003149 dex.

For fully independent choices the joint distances were 0.000628 and
0.000255 dex. At 90 per cent recovery of the closest fixed pair the
ideal positive speed errors were 2.60 and 6.65 per cent using all
six log speeds. Removing a constant and a slope reduced the errors
to 0.039 and 0.019 per cent. The calculation uses a discrete halo
grid and synthetic circular motions. The results provide no evidence
for an observational preference or a live cosmological halo response.
