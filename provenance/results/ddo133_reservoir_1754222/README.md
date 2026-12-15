# DDO 133 radial mass exchange

Grammar job 1754222 ran [revision dab0d33](https://github.com/kjhan0606/LagRamses/tree/dab0d33bb783c9181a78d3a43c36359a479302c2).
The [density measurements](../ddo133_hiwalls_1754218/README.md)
and fixed gravitational fields are common to both boundary choices.
The 11 and 16.5 arcsec widths smooth log surface density. The three
domains cover 88–186, 76–198 and 64–210 arcsec. Every comparison
uses 1 arcsec gas spacing, 128 azimuths, 62.5 pc gravity cells and
60 time steps per 10 Myr. Observed velocities remain sealed.

## Boundary prescription and conservation

The closed model imposes zero radial mass flux at both walls.
The reservoir model sets the exterior state at each edge to the
unperturbed density, zero radial speed and the equilibrium specific
angular momentum of the adjacent cell. The radial Rusanov flux
subtracts the equilibrium pressure and allows exchange in either
direction. A fixed exterior is an idealization that can reflect
waves. It does not model accretion from a live surrounding disc.

The [audit](products/audit.csv) integrates both edge fluxes using
the same two stages as the gas update. Net mass and angular momentum
exchange are normalized to the initial totals, with positive sign
for gain. The residual angular momentum balance includes the applied
torque. The control tests zero exchange for closed walls and for
unforced equilibrium reservoirs.

The [comparison](products/changes.csv) uses norms of the six-ring
[complex velocity contrast](products/rings.csv) in km/s.
Boundary measures the change between the two prescriptions on the
same domain. Inner measures this change on the middle four rings.
Step compares the closed solution to the earlier adaptive step
choice. Closed_move and open_move compare adjacent domain sizes
within each prescription. The norms account for changes in both
amplitude and phase.

## Results

Across all times and models the maximum absolute net mass and
angular momentum exchanges reach 5.13% and 1.25% of their initial
totals. The normalized balance residuals remain below 6e-17 and
3e-17, respectively.

| Smoothing (arcsec) | Time (Myr) | Closed first move | Reservoir first move | Closed second move | Reservoir second move |
|---:|---:|---:|---:|---:|---:|
| 11 | 60 | 0.168 | 0.110 | 0.036 | 0.024 |
| 16.5 | 60 | 0.174 | 0.114 | 0.038 | 0.025 |
| 11 | 120 | 0.688 | 0.336 | 0.224 | 0.140 |
| 16.5 | 120 | 0.725 | 0.368 | 0.241 | 0.153 |

The reservoirs reduce sensitivity to moving both boundaries.
At 120 Myr the switch from closed walls to reservoirs changes the
contrast by 0.784–0.817 km/s on the smallest domain and by
0.098–0.101 km/s on the widest domain. At 60 Myr the widest-domain
change stays below 0.00043 km/s, although moving to this domain
still changes the reservoir solution by 0.024–0.025 km/s.

The model lacks an independently constrained external flow or
forcing age. The reduced sensitivity alone cannot justify choosing
a boundary prescription or a preferred epoch for gravity inference.
