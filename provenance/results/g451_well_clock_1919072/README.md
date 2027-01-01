# Native gravity at the G451 gas density peaks

The [original search](../g451_well_history_1918986/) identifies density
maxima before it tests whether the surrounding gas can escape. A saved
ΛCDM potential can lag the gas. To measure the effect at fixed density,
we sample every maximum with full coverage at both radii, including
those that fail the original energy test. Each selected cube extends
12 level-12 cells from its centre along each axis. Overlapping cubes share
samples. If no peak has complete coverage at an epoch, we skip that replay.

The [private build](../../tools/g451_well_clock_build.sbatch) reads
the saved potential before the call to `rho_fine`. That routine reuses
`phi` for refinement, so reading it just before the first gravity
half-kick would give a different field. We cancelled the first build
[before it ran](cancelled.txt) and submitted [1919060](corrected.txt)
with the earlier sampling point. We read the refreshed potential, force
and gas momentum after the new half-kick and before the gas advances.

The [reader](../../tools/g451_well_native.py) checks each selected
native leaf against the checkpoint, including the potential, force,
density, momentum and energy. Each address must occur exactly once
in each phase on the same rank. The momentum change must equal the
difference between the two half-kicks, and the internal energy must
agree within the stated numerical tolerance. We repeat the original
classification before replacing any field. The [comparison](../../tools/g451_well_replay.py)
then measures changes in the escape barriers, central energy margins
and enclosed gas fractions. Only fully measured peaks enter the new
catalogue. Matches across two sampled times do not establish that
the gas is bound or that it forms a rotating disc.

Grammar [job 1919072](replay.txt) depends on both 1919060 and 1918986.
It requests eight CPUs for up to 50 minutes at reduced priority.
The [effective inputs](policy.txt) allow one diagnostic step at each
of redshifts 58.83 and 48.98. No new snapshots or backups are scheduled.
The run hashes and removes only its temporary streams and masks after
both reports pass verification. The code preserves the original snapshots.
At submission, the build and comparison were pending. The [20 tests](tests.log)
and [five-cell Fortran exchange](clock_test/result.txt) use synthetic data.

The [cleanup check](cleanup-checked.json) covers the [test caches and BIMOND copies](../rar_raw_cleanup_20270101_test_data/)
and [uniform-grid duplicates](../g451_uniform_duplicates_20270101/).
We confirmed that the 27 files and nine symbolic links in the ledgers
were absent and that all 13 distinct named replacement files existed.
The 9,564,930,048 bytes of released storage count regular files once.
The [small test streams](clock_test/removed.tsv) are separate.
