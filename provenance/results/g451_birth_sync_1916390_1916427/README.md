# QUMOND gas synchronization after stellar births

The QUMOND MPI calculation exchanges the gas at all levels before the
stellar birth sweep. Star formation updates gas on the level receiving
new stars and can change that level's conserved variables through the
primitive-variable conversion. Each occupied level now refreshes its
own gas and the coarser levels that receive its restricted state. The
finer levels have already been synchronized. An empty level has no
birth update and requires no further exchange.

The first G451 L13 QUMOND step logged occupied levels 1–13 and used
levels 8–20 for stellar birth. In that mesh the birth loop can reduce
its level refreshes from 169 to 63. This count covers the birth
sweep in that mesh. The refinement pattern and measured execution
time can change in the subsequent integrations.

Grammar job 1916390 compared the verified cooling executable with the
same build after recompiling only the QUMOND runtime. Each arm ran eight
steps on the same four ranks and wrote one test snapshot. All 250 HDF5
datasets, attributes, 128 cooling records, 65 birth records, 228 stellar
feedback records, 171 AGN feedback records and 18,981 accretion records
agreed. The final states contained 65 stars and two black holes.
The small test's timer totals were 7.537 and 7.510 seconds.
[Verification and timings](result.json) and [output policy](policy.txt).

The verified release is in
`/gpfs/kjhan/RAR_QUMOND/builds/g451_l13_q_birth_sync_1916390`.
Grammar planner 1916427 waits for the original L13 outputs 1915476 and
1915477. Its first QUMOND restart checks the optimized binary, its input
writer and the recorded comparison. The fallback uses the verified
cooling build if its hashes match. Registrar 1916429 checks the same
proof before using the high-resolution output in the redshift-71
comparison. The original L12 plan is 1915742.
[Job IDs and dependencies](jobs.psv) and [regression tests](tests.txt).
