# Coexisting primordial and enriched star particles

Grammar 1752410 ran the same paired CDM and gas test as 1752395
with CPU build 1752310. Both decks changed only n_star from 0.01
to 0.001 H atoms per cubic centimetre. This sensitivity test used
one CPU, 8 GiB and a 15-minute limit. The actual decks were
/gpfs/kjhan/RAR_QUMOND/runs/g434_popiii_steps_1752410/allow/effective.nml
and /gpfs/kjhan/RAR_QUMOND/runs/g434_popiii_steps_1752410/block/effective.nml.
With nstepmax=4, noutput=1, aout=1.1, tout=1e100 and both periodic
intervals 1000000000, there were zero dumps and backups. Initial free
space was 192121587892224 bytes.

The third update produced 40 births including 25 with positive Z
inside the enriched history. The fourth update recorded 90 primordial
transactions and 25 nonprimordial transactions, matching the cumulative
birth counts by population. Another 23 enriched stars formed in this
last update. The blocked run formed none. Transaction counts include
zero-return intervals. Classification here checks population counts
and the primordial age histories, not a persistent ID match across MPI
ranks. The initial gas was explicitly metal free. No birth tested the
open interval between zero and the minimum positive grid point.

The paired baryon difference stayed below 1.2e-15 in code units.
The reported maximum relative error compares primordial transfers
against the integrated IMF. It is not a calibration error for enriched
yields or a measure of convergence. The artificial density criterion,
coarse mesh, restricted IMF and thermal coupling are unsuitable as
estimates of the cosmic fraction of first-generation stars.
