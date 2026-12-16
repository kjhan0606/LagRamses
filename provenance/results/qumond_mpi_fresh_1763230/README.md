# Black hole formation in the distributed QUMOND solver

Grammar simulation 1763221 started from a periodic gas box at \(a=0.02\)
with no black hole. The validation used the fixed mesh, gas density,
and opposed gas velocities of the prior fresh-seed test and assigned
the same nonzero initial heavy-element abundances as the stellar fixture.
Grammar audit 1763230 checked the original simulation receipts on one
and four MPI ranks. The audit did not evolve the gas again.

Both decompositions formed a single seed of \(10^5\,M_\odot\) in the third
common-time step. The gas lost the mass and momentum assigned to the seed.
The newborn black hole began accreting and returning AGN heat in the
fourth step. Both calculations ended with \(4.091258059\times10^{-9}\)
code mass units in the black hole and had the same net energy deposition.
The two cases wrote zero snapshots and backups. The paired calculation
tests the source order and mass ledger in a synthetic overdensity.
