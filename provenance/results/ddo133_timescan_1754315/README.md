# DDO 133 gas response with finer sampling of forcing age

Grammar 1754315 used 6b962f4. The first code commit 23fa7d3 lacked a cadence argument after a concurrent change to the projected harmonics. The submitted revision includes both options. The calculation reproduced all 96 six-ring vectors from the [previous family search](../ddo133_age_1754249/) for QUMOND and one DC14 halo (offsets −0.15, −0.11) to an absolute tolerance of 1e−11 km/s. The integrator took 72 steps per 10 Myr without bisection. Samples start at 2.5 Myr. Candidate ages start at 5 Myr when the nonaxisymmetric forcing reaches full strength.

The [matches](products/matches.csv) hold the gas profile and boundary condition common within each pair. The grid labelled old uses 10 Myr steps from 10 to 120 Myr, finer uses 2.5 Myr steps over that interval, and extended covers 5 to 180 Myr at 2.5 Myr steps. The 64–210 arcsec annulus has either closed edges or equilibrium reservoirs. We used both 11 and 16.5 arcsec smoothing.

| Fixed source at 60 Myr | Alternative | Nearest sampled age (Myr) | Six-ring distance (km/s) |
|---|---|---:|---:|
| DC14 | QUMOND | 12.5 | 0.429–0.445 |
| QUMOND | DC14, closed | 115 | 1.993–2.000 |
| QUMOND | DC14, reservoirs | 117.5 | 1.984–1.991 |

For these sources the finer and extended searches agree. Both coarse endpoint matches moved into the interior. Distances use the norm of complex third harmonics at a common pattern orientation. They do not include instrumental response or noise. The ages are conditional on the imposed forcing history and have no independent observational calibration.

[Trajectories](products/rings.csv) · [Conservation](products/audit.csv)
