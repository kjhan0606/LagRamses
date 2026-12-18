# Gas field alignment at fixed positions at z = 99

Grammar 1774336 read both seed-zero MUSIC gas fields from 1772889. It used
the [registered positions](../peak_parent_sites_1773452/README.md) without
selecting on alignment. Each periodic sphere contains 257 or 2,109 parent
cells at radius 4 or 8 cells (1.5625 or 3.125 comoving Mpc/h). We removed
the local mean of each component and normalized the vector dot product
across the sphere. Every cell has equal weight. The large sphere tests
sensitivity to aperture size. Neither sphere duplicates the Group 434 mask.

| Seed-zero sample | Count | Median velocity r at radius 4 | Median after removing wavelengths above 25 Mpc/h |
| --- | ---: | ---: | ---: |
| Q input gas peaks | 54 | 0.1924 | −0.1214 |
| LCDM total matter peaks | 13,610 | 0.1067 | −0.1265 |
| Uniform controls | 8,192 | 0.1375 | −0.0877 |

The entire box gives 0.6096 and −0.2040 for velocity and 0.0828 and
−0.0507 for density contrast. The filtered branch zeros modes of integer
radius below four in both models. This changes the wavelength support
within a common box. It does not reproduce a smaller box's discrete
lattice or change the initial peak coordinates. Nearby regions overlap.

In alignment.npz, centres lists the original xyz positions in Q, LCDM,
random order. Arrays all4, all8, no_long4 and no_long8 have axes site,
field (density, velocity), statistic (correlation, Q scatter, LCDM scatter).
The scatters are centered rms values. Velocity is in km/s. Both fields
are baryonic even where the peak selection used total matter.
