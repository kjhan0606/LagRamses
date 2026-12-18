# Group 434 gas correlations in the original zoom region

Grammar 1774311 checked the two level-eight GRAFIC inputs at z = 99.
Grammar 1774308 projected the HDF5 leaves at z = 85.8723 onto the same
256³ parent grid. Both analyses use the identical 15,116 marked cells.
The initial fields are parent inputs. The evolved fields include finer
levels, so a change between these measurements also includes projection
and initialization effects.

| Spatial statistic | Initial parent | Evolved gas |
| --- | ---: | ---: |
| Density contrast correlation | −0.2280 | −0.2137 |
| Peculiar velocity vector correlation | −0.4197 | −0.4934 |
| Specific thermal energy correlation | unavailable | −0.2355 |

For each field we removed its regional volume mean in each model. For
velocity we pooled the three centered components in a normalized dot
product. Every parent cell has equal weight. Within each parent cell we
integrated mass, momentum and thermal energy before computing velocity
and specific thermal energy. The regional mass, mass-weighted velocity
and specific thermal energy agree with the independent leaf sums in
[1767729](../g434_fullphysics_pair_1767729/README.md).

The negative correlations already occur in the initial input. They do
not establish a dynamical reversal. Removing a regional mean and pooling
scales differs from correlating individual Fourier shells over the full
box. The region was chosen using LCDM. The backgrounds, matter content
and transfer functions differ. These data cannot isolate gravity or
predict the rotation curve of a matched galaxy.

The first check (1774301) rejected a difference in omega_b between
decimal 0.0493017 and its binary32 representation in GRAFIC. The revised
check requires the exact values in the two decks. It preserves the
epoch and physical volume checks. Only the fresh LCDM route is active
for the next epoch. The checkpoint continuation stays on hold.
