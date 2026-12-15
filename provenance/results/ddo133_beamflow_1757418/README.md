# From DDO 133 gravity to projected gas velocities

Grammar 1757418 at 556f7022 uses 72 time steps per 10 Myr. The [refined run](../ddo133_beamflow_1757419/README.md) doubles this count. Both use two centres, the [four gas maps](../ddo133_beamgap_1757396/README.md) and three prescribed fields. QUMOND uses baryons alone. NFW and DC14 add their nominal stellar-mass assigned halos to the Newtonian baryonic field. The extended stellar light has M/L 0.3. The cold monopole contrasts must reproduce the stored static values.

At each centre hold the initial robust gas tracer profile and 11 arcsec smoothing fixed across all maps. Each law starts in its own pressure-supported axisymmetric equilibrium. Use the existing two-dimensional isothermal annulus from 64 through 210 arcsec, 128 azimuthal cells, 8 km/s sound speed, closed boundaries, a 5 Myr ramp, pattern speed 10 km/s/kpc and damping at half the local angular frequency. Follow the nonlinear response to the first five angular modes for 120 Myr. The gas is a tracer in the fixed field. This excludes self-gravity updates, feedback and cosmological assembly.

Each stored epoch contains six intrinsic line-of-sight harmonic fits and synthetic spectra projected through the two beams with fixed positive robust emission weights. The spectra use no added noise. Compare bare circular speeds, pressure-supported speeds, intrinsic first cosine coefficients and beam-projected coefficients separately. The intrinsic projection uses each true centre. The spectral fit uses the common sky apertures, including the offset for Iorio. The change between these stages therefore includes centring and line fitting. No measured galaxy velocity was used.

The baseline robust QUMOND spectral coefficients must reproduce the earlier synthetic spectra at both centres and both beams within 1e-8 km/s. The [comparison](../ddo133_flowcheck_1757425/README.md) independently reconstructs each bend from the saved coefficients.

[Time series](products/tracks.npz) · [Bends](products/bends.csv) · [Conservation checks](products/audit.csv)
