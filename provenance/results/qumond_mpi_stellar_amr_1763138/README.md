# Stellar evolution on a distributed adaptive QUMOND mesh

Grammar job 1763138 evolved the periodic stellar drift fixture for eight
common-time steps on one and four MPI ranks. Both calculations changed the
mesh seven times. The verification compared 1035 stellar states across
the mesh changes in each calculation and checked each stellar identity,
position, mass and velocity at the change. The code also checked that
stellar birth and enrichment histories were preserved.

The four-rank case recorded 19 changes in base-grid ownership and nine
periodic crossings. Each case formed 335 stars and returned the same total
metal mass over 1158 feedback updates. The largest relative remap error
across the conserved gas inventories was \(3.46\times10^{-14}\) with one rank
and \(7.86\times10^{-15}\) with four. The largest relative change in combined
gas and stellar mass was \(1.38\times10^{-14}\) with one rank and below
\(2.45\times10^{-15}\) with four. Both calculations wrote zero snapshots
and backups. The mesh evolved while the spatial rank decomposition remained
fixed. The calculation used neither black holes nor active galactic nucleus
feedback.
