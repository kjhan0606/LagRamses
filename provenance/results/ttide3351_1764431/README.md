# Exterior odd forces in the mass-selected NGC 3351 parent sample

Grammar 1764431 at a084daab uses the verified z=0 one-fluid snapshot and all [24 photometric mass analogues](../tparent3351_1764368/README.md). Both centres reproduce their earlier inner counts. The code takes all particles within 1 Mpc by periodic minimum image, irrespective of halo membership. It excludes the interior of each chosen multiple of R200c and uses the full particle mass. No particular stellar disc axis is assigned. HOP and shrinking-centre estimates come from the same haloes.

The two orthonormal radial contrasts remove the entire exterior dipole, which is constant in Cartesian acceleration. Half-turn differencing removes even degrees. We sum degrees 3, 5, 7 and 9 using the exterior Newtonian Green function and average squared contrast over the full sphere with an 11 by 22 Gauss–Legendre and uniform-azimuth rule. This equals the expectation for random disc orientations. It cannot recover actual alignment. The [individual table](tides.csv) includes an upper bound on the RMS error from degrees above nine using absolute values of all terms from degree 11 upward. The x direction is checked against direct summation. The isotropic comparison holds particle radii fixed and randomizes directions analytically. It is a reference noise scale for the measured particle cloud.

For scale, divide by the smaller of the two fine-grid CO joint RMS differences at the same stellar normalization. The [summary](summary.csv) uses the sample minimum, median and maximum separately for each centre definition. The comparison is a diagnostic on model forces. It does not measure a gravity preference, a MOND external field effect or a fit to NGC 3351.

| Inner cut | HOP median | Shrinking centre median | Maximum across either centre |
|---|---:|---:|---:|
| 0.125 R200c | 1.96% | 0.91% | 2.97% |
| 0.25 R200c | 0.208% | 0.130% | 1.034% |
| 0.5 R200c | 0.0145% | 0.0131% | 0.0991% |
| R200c | 0.00109% | 0.00131% | 0.00652% |

The first cut spans 24.37–30.92 kpc. At this cut the median conditional isotropic RMS is 0.64 percent for HOP and 0.71 percent for the shrinking centre. Some measured values are close to this scale. The largest omitted-degree bound is below 0.0014 percent of the reference signal. The calculation cannot constrain the inner halo or tides beyond 1 Mpc and does not include baryonic response. The coarse centres differ considerably. Retain the full range in interpreting this diagnostic.

Verify with `sha256sum -c artifacts.sha256`.
