# Gas structure in the uniform 100 Mpc/h parents

Grammar 1776025 read 1774530 and 1774585 at a = 0.020007157295234
and their seed-zero GRAFIC inputs. Both snapshots passed the periodic
grid coverage, gas mass and registered density checks. The mass-weighted
RMS speeds were 31.65 km/s for QUMOND and 72.00 km/s for LCDM.

| Mean k (h/Mpc) | Density RMS Q/L at z=99 | Q/L near z=49 | Initial correlation | Final correlation |
|---:|---:|---:|---:|---:|
| 0.089 | 0.15958 | 0.48148 | 0.9105 | 0.9085 |
| 0.196 | 0.08572 | 0.25805 | 0.2920 | 0.3229 |
| 0.400 | 0.00640 | 0.05863 | -0.2155 | -0.0740 |
| 0.806 | 0.0000314 | 0.02367 | -0.0548 | -0.0037 |

The initial density contrast in Q uses a GR baryon-only transfer. Its
relative amplitude rises in each listed band, yet the gas has much
less small-scale structure at the endpoint. The ratios are square roots
of ratios of band powers. These two models have different initial fields
and backgrounds. A single box and two epochs do not determine halo
abundance, collapse time or a galactic acceleration relation.

See bands.csv for powers and cross.csv for comparisons. Fourier radii
are in units of 2π/100 h/Mpc. Bins include the lower edge and exclude
the upper edge except at radius 112. The counts include conjugates.
Density power has units (Mpc/h)³. Compression is minus the comoving
divergence of peculiar velocity in km/s per Mpc/h. For a band with
RMS amplitudes x,y and normalized real cross spectrum r, the variance
of the difference equals (x-y)² + 2xy(1-r). The second term can also
reflect amplitude variations within the bin. In particular a small
broad-band correlation alone cannot demonstrate random phases.
Weak initial velocity bands can be sensitive to binary32 rounding.
The first bin contains only 26 modes including conjugates.
