# Gas refinement during the cooling restriction

Grammar 1791570 linked the same test driver to the objects from
1791552 (18 variables, ΛCDM) and 1791551 (19 variables, QUMOND).
Both builds used d7a1072f. Both passed the fixed-epoch force checks
with and without the Fourier preconditioner. The build with 19 variables
also ran the two birth and enrichment tests in [birth.log](birth.log).

The driver calls userflag_fine on two active grids that occupy
different index blocks. Gas at the threshold counts. Exactly half of
the mass in the target region does not suffice. The last hydro field
carries the target mass density in each case. In the 19-variable case
the preceding field deliberately gives a different answer.
Each executable set three new flags and preserved one existing flag.
A second call added none. The ordinary cooling restriction, initialization
and an increased threshold for a fixed proper resolution each suppressed
the new flags as expected. Inactive grids and the coarse cell were unchanged.

The optional REFINE_PARAMS variable rar_early_gas_refine defaults to false.
It applies only to adaptive birth masks, below the specified birth level,
when the ordinary cooling restriction would have stopped refinement.
It does not relax the birth criteria. It uses the native mass_sph of
each calculation. Equal numerical factors need not imply equal mass
thresholds in physical units. The flag comparison uses identical test
masses and does not measure the force in either zoom. The driver uses
two threads on one MPI rank and performs no time evolution.

To verify the files run `sha256sum --strict -c artifacts.sha256`.
The absolute paths in inputs.sha256 refer to the two builds on Grammar.
