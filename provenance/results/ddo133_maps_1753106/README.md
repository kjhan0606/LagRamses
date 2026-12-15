# DDO 133 maps and comparison chosen before the force calculation

Grammar 1753106 completed on grammar007 in 5 s at revision
[6acc5af](https://github.com/kjhan0606/LagRamses/tree/6acc5af6a17400386b9c2d0c667d0d91be54eb1e).
The [stellar prescription](../ddo133_light_1753075/README.md)
gives 4.1432e7 and 6.1010e7 solar masses without and with the faint
outer component, respectively. The cut model terminates
at 170.5 arcsec and the extended model includes light to 414 arcsec.
The robust gas map gives 1.3986e8 solar masses and the natural map
gives 1.2387e8 solar masses including helium. Negative flux amounts
to 0.049 per cent of the signed robust total. No H I annuli required
merging. All 11 pairs have positive nearest pixel H I support at all
15 radii for both maps, both orientations, and both origins.
See [masses](products/masses.csv) and [coverage](products/pairs.csv).

The four compressed files store stellar and gas masses in solar masses
on a 32 kpc square with 512 cells per side, row order y then x, and
the coverage flags. The stellar and gas sources retain the common sky
coordinates. The 16 combinations vary the two light profiles, two gas
reductions, two position angles, and two centres.

## Registered comparison

Use identical baryonic maps for QUMOND and Newtonian gravity. Give
stars and gas exponential heights of 0.30 and 0.20 kpc. Adopt the
project simple interpolation function at 1.2e-10 m/s² and solve both
periodic Poisson equations on uniform grids. Use 32 kpc with 256 and
512 cells per side and 64 kpc with 512 cells per side. Check the
density against the lagRamses map format at 64 kpc with 256 cells.
Use the 32 kpc box at 62.5 pc as the finest prediction. Compare
against 125 pc in the same box, then vary the box at 125 pc. Keep
the effects separate. The calculation tests static fields.

Use the existing NFW and DC14 population grid with offsets of
−0.15, 0, and +0.15 dex in stellar mass and −0.11, 0, and +0.11 dex
in concentration. Assign each halo from the corresponding stellar
mass. Use the existing DC14 mass ratio domain and report extrapolation
in radius. No observed rotation curve or velocities enter the analysis.

Follow the [published ring selection and bar limits](../ddo133_baryons_1674140/README.md).
Use all 20 triplets beyond 1 kpc with adjacent spacings of at least
33 arcsec and separately all four exploratory triplets beyond 1.85 kpc
with spacings of at least 22 arcsec. No triplet meets both strict cuts.
A spacing of 22 arcsec is smaller than the largest natural beam
width on the disc plane. Do not count overlapping triplets as
statistically independent measurements.

Following the Astra 6.3 review on 2026-12-15, form the signed bend
of log10 acceleration at the middle radius relative to an interpolation
in log radius. Use the median of 64 radial components before and
after subtracting the central acceleration. Also compare the azimuthal
mean and verify invariance under the frame change. A logarithmic bend
requires a positive ring summary. Separately report cases with any
outward forces. Circular speeds inferred from a ring summary are
proxies for the force and do not model bar streaming.

For each halo family minimize the maximum absolute difference of the
two bend vectors. A single model choice must hold for every radius.
Compare matched map choices first and independent alternatives
separately. Keep the grid and summary statistic common to both
models. Record the closest pair, the largest mismatch for the pair,
the ranges at each triplet, and the numerical changes of each vector.
The finite set gives no continuous lower bound or detection probability.
