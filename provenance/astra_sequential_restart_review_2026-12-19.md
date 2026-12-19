# Astra review of the QUMOND sequential-seed startup

The calibrated checkpoint from Grammar 1782177 uses synchronized schema 2,
source mode 63, generation and coarse step 8, and previous step 7. Its
`particles/mass` dataset has zero rows; the startup audit found no stars or
sinks. The snapshot is at a = 0.01007596192292711. Its data file and full
hashes remain in the original run directory.

In `poisson_commons.f90`, sequential seeding adds bit 64 to the checkpoint
source mode. `qumond_evolution_begin` rejects a mismatch between the
restored and requested source modes, so the current 63 checkpoint cannot
simply be restarted with mode 127. The earlier 1781748 test validated a
127-to-127 restart, not a 63-to-127 change. Changing HDF5 metadata by hand
would not establish equivalence and is not an accepted transition.

Astra recommended preserving the ongoing mode-63 comparison and starting
the latest mode 127 from the same calibrated initial fields. The original
eight-step output took about 49 minutes to produce on 16 ranks, so rerunning
that prefix avoids an unvalidated conversion. If a later step-160 output
still has no particle formation history, a separately designed opt-in
transition could be evaluated to save a longer rerun. It would require
explicit all-rank agreement, an empty present and historical sink roster,
verified source and physics settings, synchronized clock and AMR ownership,
new-mode provenance, and negative tests; it has not been implemented.

Grammar 1782656 built the latest sequential-seed and cooling-failure code
in an isolated CPU build with NVAR=19 and QUMOND_CHEB8=1. Grammar 1782687
uses the original calibrated inputs and namelist with sequential seeding
enabled, after the old reference and new build succeeded. It requests
16 MPI ranks, 20 GiB per CPU and up to five hours without explicit node
count or exclusive access. The effective namelist is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_sequential_calibrated_series_1782687/effective.nml`.
It has `noutput=1`, `aout=1.1`, `tout=1e100`, `foutput=8`, and
`fbackup=1e9`: one new step-eight snapshot is expected at 12–16 GiB,
with no backups and a total 32 GiB run budget. Its audit requires mode
127 and no births and compares global quantities with the original run.
Cooling uses the original default iteration limit; merely compiling the
extended-iteration option does not activate it.

This comparison covers only the empty early state. It does not prove
cellwise identity, multi-node restart accuracy, or equivalent physics once
stars or black holes form. The later run and its checks must be examined
before interpreting the mode-127 trajectory.

Grammar 1782778 waits for the new startup to succeed. It independently
matches octs by integer coordinates at levels 8–14, verifies the leaf
topology and empty particle and sink inventories, and records cellwise
differences in all 19 hydrodynamic variables, the potential and three
gravity components. The comparison is insensitive to the order in which
MPI ranks wrote octs; a synthetic permuted-order and injected-difference
test passed. It requests one CPU, 24 GiB and at most one hour, and writes
no new snapshot. A completion marker means differences were measured,
not that an unselected scientific accuracy threshold was satisfied.
