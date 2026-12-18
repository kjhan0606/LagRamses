# Gas spectra from a 100 Mpc/h baryon-only Newtonian control

Grammar 1773947 read the z = 99 GRAFIC gas fields and the uniform 256³
snapshot from 1773038 at a = 0.02003385347. It verified Parseval's identity,
unique grid coverage, mean gas mass, contrasts at 54 registered sites and
mass-weighted rms speed (2.85619731 km/s). For the independent phase and
component check see [MUSIC replay](../peak_parent_music_1772889/README.md).

Each row averages the measured grid modes with integer radius in [lo,hi),
including 112 in the last bin. Multiply radii by 2π/100 for k in h/Mpc.
We count conjugate modes and apply no window correction. Pdelta has units
(Mpc/h)³. Pvelocity sums the three gas velocity components and adds a
factor (km/s)² to those units. Compression uses −i k·v with comoving k,
so its spectrum adds another factor (h/Mpc)². The r columns give normalized
real cross spectra. At mean k = 0.400 h/Mpc, Pdelta grew by a factor
of 4.01 and the density correlation across epochs was 0.99997.

Direct transverse projection gives 6.19e-16 (km/s)² over the selected
modes. Rounding each component once to binary32 allows a total mean
square error up to 7.94e-15 (km/s)². This is compatible with rounding
but does not identify its origin. The per-band relative rms bound assigns
the entire rounding budget to that band and divides by its recorded rms.
It reaches 1.645 at radii 96–112. The measured 7.82% transverse fraction
there cannot establish primordial vorticity. This bound covers only final
IC storage, not transfer errors, hydro truncation or subsequent growth.

Grammar 1773955 uses this same analysis at revision 73515e68 conditional
on successful QUMOND, Newtonian and two ΛCDM runs at a common epoch.
No snapshots are produced by the analysis.
