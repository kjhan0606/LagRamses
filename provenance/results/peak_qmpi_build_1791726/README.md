# Experimental four-rank primordial source

Grammar 1791726 compiled dba75d5a from an isolated archive, with the
19-field CPU layout, HDF5, FFTW, wide Morton keys, thermal stellar
feedback, the pinned primordial table and RAR_POPIII_Q_MPI=1. Both
fixed-epoch test settings passed. The compiler commands and the
executable and input digests are in this directory. build.sha256
refers to the complete build on Grammar.

Only the extra opt-in branch permits the synchronized, regridded MPI
QUMOND test with source mode 127, the composite birth mask and early
gas refinement. Ordinary ΛCDM, serial and other QUMOND restarts
receive no new permission. The experimental binary appends two
values (15 and 1) to the full stellar model vector. This deliberately
makes its stellar checkpoints incompatible with ordinary builds.
The private input table is not distributed.

In this experiment each primordial commit logs the immutable ID,
step, receiver owner and two binary64 age patterns. The existing
transaction records describe the source, the particle debit and the
local change in the gas. The inventories after reverse exchange give
a separate check on the global gas state. This build is for evaluation
under the [reviewed plan](../peak_primordial_fable_20261220/).
