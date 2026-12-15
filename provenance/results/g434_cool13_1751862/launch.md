# Group 434 adaptive cooling at z = 99

Grammar 1751862 runs one adaptive startup on eight CPUs with 256 GiB
and a two-hour limit. The actual deck is
/gpfs/kjhan/RAR_QUMOND/runs/g434_cool13_1751862/adaptive/effective.nml.
The deck differs from 1751770/adaptive only in the thermal settings.
The [design](../../g434_cic_trace.md) lists the native FRW clock,
primordial composition, integrated energy checks and trace selection.

The L8–12 GRAFIC fields have a ceiling of L13. The base solver uses FFTW.
Fine convergence failures are fatal. Metal tracers include primordial
H and He. Star formation, stellar feedback, black holes, AGN, dust
and radiation transport remain off. The first update uses nstepmax = 0.
With noutput = 1, aout = 1.1, tout = 1e100 and foutput = fbackup =
1000000000 the run schedules zero dumps and backups, totalling zero
bytes. Free space at launch was 192545179041792 bytes. This record
covers launch only.

## Outcome and scope of the recovered diagnostics

The solver finished. The inventory check failed and dependent 1751882
was cancelled. The original failure and raw log are preserved. Grammar
1752174 independently checked the initial phase and reported CIC counts.
The 8,994,816 tagged particles gave full L12 counts in eight move and
nine synchronization calls with no traced fallback. The full volume
had 1,877,231 and 2,130,987 fallbacks, respectively. These are repeated
visits. They do not establish an accurate force or a valid particle tree.

The inventory counts 75,559,226 distinct rank-local slots in aggregate,
with CDM mass 0.843486669364938. Its repeated-slot counter is 173,769,050.
merge_tree_fine joins child lists to parent lists without clearing child
heads. At base cooling, levels 9 through 12 have merged up to L9.
Assuming every ancestor is active on the same rank gives 173,778,844
repeat visits from the final move at each level. The deficit of 9,794
is unresolved. Reception grids participate in merging but the inventory
visits only active grids. Verify ancestry and same-level uniqueness
explicitly before changing the full audit. The data do not identify
9,794 missing physical particles. No thermal pass was issued.

Analysis 1752185 depends on adiabatic job 1751770 and compares only
CIC visit counts using the same failed thermal record.
