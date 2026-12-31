# Verified G451 level-13 initial conditions

Grammar job 1912083 completed at 02:43:19 KST on 1 January
2027 after 2 h 29 min of allocation time. The
ΛCDM and QUMOND generators ran for 94 min and 48 min 29 s,
respectively. Their peak task RSS was 215.8 and 182.3 GiB.
Both runs generated GRAFIC fields at redshift 99.

The two models used the same six white-noise files from levels
8 to 13. The generator verified the full mask at each level and
found 245,206,888 marked level-13 cells in each model. All 2,015
traced parent cells have full level-13 coverage. The phase audit
compares the new lower-level fields with the original G451 L12
geometry. The relative white-noise L2 differences on the shared
cells are 3.86 and 3.16 per cent at levels 11 and 12, respectively.
The new L12 views derive from the L13 files for the planned
resolution comparison.

The [Slurm record](slurm.psv) shows the release of the L12 view
(1912084) and hydro input preparation (1912085). The latter
provides the effective namelists for the first-step tests,
1912088 and 1912089. The GRAFIC fields and noise remain in
`/gpfs/kjhan/RAR_QUMOND/initial_conditions/g451_l13_ic_pair_1912083`.

The staged manifests and summaries record the generator and field
digests. The two MUSIC configurations and generator logs are
compressed with their original bytes. The archive contains metadata
and logs.
