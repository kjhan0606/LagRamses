# DDO 133 gas motion with matched mean radial gravity

Grammar 1754603 ran d46c5b7. The [shell construction](../ddo133_shellbound_1754588/) now fits the complete tracer grid, 64–210 arcsec at 1 arcsec steps. It uses 4096 azimuths in the force extraction. The fit on this denser and wider interval differs from the separate fits at observed ring radii. The P3 and Iorio centres share inclination 38.9°, PA 20°, M/L = 0.3 and robust H I weighting. We apply a common 5 Myr ramp, pattern speed, initial pressure prescription and 11 arcsec density smoothing.

* q evolves gas under the QUMOND monopole and modes 1–5.
* switch holds the QUMOND monopole fixed and replaces modes 1–5 by the Newtonian baryon field.
* positive adds the spherical nonnegative density solution to the Newtonian field. It reproduces the QUMOND monopole at every gas radius in both geometries.
* decreasing imposes nonincreasing density. The minimum peak circular speed differences are 0.439 km/s about P3 and 0.03155 km/s about Iorio.
* dc14 uses the previous fixed halo at offsets (−0.15, −0.11). This and q reproduce the P3 closed-edge [parity reference](../ddo133_parity_1754407/) third harmonics to 1e−10 km/s.

At 60 Myr the six complex third harmonics differ between q and positive by 2.438–2.439 km/s for P3 and 2.118 km/s for Iorio. Removing a constant and log-radius slope in each quadrature reduces the distances to 0.279–0.281 and 0.261 km/s. Ranges cover closed edges and equilibrium reservoirs. These Euclidean norms are neither per-ring amplitudes nor detection significances. Full first and third harmonics together differ by 2.999–3.004 and 2.852 km/s respectively. The matched force isolates nonaxisymmetric forcing within this prescribed model. A nonspherical halo, gas self-gravity or another forcing history could change these numbers.

The first and third harmonics are projected at fixed pattern orientation before instrumental smoothing. No observed velocities enter. The ages in distances.csv minimize the joint distance for each QUMOND source over the halo trajectory.

[Mass profiles](products/profiles.csv) · [Coefficients](products/coeff.csv) · [Distances](products/distances.csv) · [Integration checks](products/audit.csv)
