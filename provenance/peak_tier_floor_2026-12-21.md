# Maintaining the intermediate resolution in a nested ΛCDM zoom

The [initialization repair](peak_tier_map_2026-12-21.md) recovered
the CDM mass classes. The next adaptive regrid still reduced the
number of L11 grids from 851,393 to 12,091. The binary stellar birth
field at L14 and the finest particle mass cut do not identify the
broader region that needs L11 resolution.

## Change and test

With RAR_GRAFIC_FLOOR_LEVEL=11, the
[refinement routine](../patch/lagRamses/flag_utils.kjhan.f90)
adds a flag at every marked GRAFIC position on L8 through L10.
The normal buffer and proper nesting rules still apply. Rank one
reads each map once. All ranks use the same cell indices in
comoving coordinates, independent of changes in domain ownership.
The code leaves the stellar birth field and the adaptive flags at
L11 and above alone. This option is off by default. It applies to
a fresh periodic GRAFIC run. The position of the floor is fixed in
comoving coordinates. It cannot follow matter across its boundary.

The [first build](results/peak_tier_floorbuild_1800268/) replaced the
flagging object alone. [Grammar 1800272](results/peak_tier_first_l_1800272/mesh.log)
finished the hydro interval but failed its analysis. The flagging
routine only ran between the two mesh reports. It could measure the
old children before requesting changes, but the run exited before
a second call. We preserve the [failure](results/peak_tier_first_l_1800272/check.err)
and exclude this job from the coverage result.

The [second build](results/peak_tier_floorbuild_1800279/) also
instrumented [amr_step](../patch/lagRamses/amr_step.jaehyun.f90).
Both builds first reproduced the 1800178 binary byte for byte.
The [build script](tools/peak_tier_floorbuild.sbatch) applies the
source changes since 20eac218 to the original dc1f2173 sources.
The [runner](tools/peak_tier_first.sh) compares both patches with
the pinned revision. With RAR_GRAFIC_FLOOR_AUDIT=1 the code bins
each active child grid centre into its parent cell immediately
after the refinement loop. An MPI sum at each required address
must give exactly one at both epochs.

The effective inputs for the two jobs are
`/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_l_eJwLFoml/effective.nml`
and `/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_l_Lja1koqO/effective.nml`.
They match job 1800180. Eight ranks with 32 GiB each run one
hydro interval from z = 99. With noutput = 1, aout = 1.1,
tout = 10¹⁰⁰ and foutput = fbackup = 10⁹ we expect no snapshots
or backups. One full dump would occupy about 7–12 GiB. Diagnostics
have an 8 GiB allowance. Initial free space was 81.7 and 81.2 TB.
Cooling, heating, stellar and AGN feedback and enrichment are on.
Dust and radiative transfer are off. This epoch does not test
feedback in a formed galaxy.

## Coverage across one step

[Grammar 1800290](results/peak_tier_first_l_1800290/floor.json)
used revision 83b6b7e6. All counts refer to distinct required
addresses. The mesh may include additional grids for buffering.

| Child level | Requested | Covered once at step 0 | Covered once at step 1 | Missing or duplicated at either step |
|---|---:|---:|---:|---:|
| 9 | 13,637 | 13,637 | 13,637 | 0 |
| 10 | 101,197 | 101,197 | 101,197 | 0 |
| 11 | 778,272 | 778,272 | 778,272 | 0 |

These L11 grids span 6,226,176 cells, including sites where the
solver uses finer descendants. The [mesh reports](results/peak_tier_first_l_1800290/mesh.log)
include buffers. The end count at L11 is 851,393. The L14 count
changes from 1,217,353 to 1,257,949, consistent with the
[control](results/peak_tier_first_l_1800180/mesh.log).

The [inventory](results/peak_tier_first_l_1800290/summary.json)
reports 34,331,326 CDM particles with the predicted initial mass
classes, of which 9,738,824 start on L14. The gas mass is
0.156513330720837 in units of total box mass. The
[tagged mass](results/peak_tier_first_l_1800290/checked.json)
differs from its initial integral by 2.66 × 10⁻¹⁵ in relative
terms. The [solver log](results/peak_tier_first_l_1800290/solver.log)
shows the base FFT and an endpoint L14 residual of 7.183 × 10⁻⁵
against a tolerance of 10⁻⁴. The job finished in 5 min 14 s
at a = 0.01000222816632185 without a snapshot or backup.

Use the [source geometry](peak_tier_source_2026-12-21.md) to
test an enlarged fine region. Before interpreting a comparison
with QUMOND, measure the acceleration at matched positions in
the interior and near refinement boundaries. This test concerns
ΛCDM mesh coverage alone. It does not establish the accuracy of
a QUMOND force at an AMR boundary, demonstrate convergence after
collapse or establish a radial acceleration relation.
