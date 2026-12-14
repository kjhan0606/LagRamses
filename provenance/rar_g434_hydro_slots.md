# Group 434 gas and tracer layout at redshift 99

The [reader](tools/lcdm_g434_l12_density_reader.sbatch) runs a
[preflight](tools/lcdm_g434_metal_layout.py) against the effective
namelist and all five staged IC directories before launching the solver.
The input manifest covers scalar_layout.json. The separate runtime log
and mass audits still apply. The parser accepts the runner's generated
one-assignment-per-line format. The layout assumes three dimensions,
NENER=0, NVAR=18 and no additional energy, dust or radiation fields.

| Configuration | Metal | Reserved elements | Explicit primordial H, He | Mask |
| --- | --- | --- | --- | --- |
| Reader 1746923 | off | none | none | 6 |
| Metal reader | 6 | 7–17 | none | 18 |
| Primordial reader | 6 | 7–17 | 7, 8 | 18 |

The passive GRAFIC index is the hydro index minus five. For the metal
variants the mask in pvar_00013 links to the original pvar_00001, a
verified copy of refmap. The reader reserves space for eleven elements.
The legacy reader has no active stellar yield channels. The primordial
files alone supply no stellar metal production.

In d6a7f13, patch/lagRamses/read_hydro_params.f90 lines 747–757 advance
ichem by one for delayed cooling and by one for virial star formation.
Either option puts element eleven in slot 18. The test ichem+10 > nvar
allows equality and cannot protect a separate zoom mask. A future model
using either option must reallocate the mask and remap every shifted
initial field and inventory index. One extra slot requires at least 19
variables and both require at least 20 with the same remaining fields.

The fixed GRAFIC mesh requires ivar_refine=0. The spatial star formation
cut in patch/lagRamses/star_formation.kjhan.f90 runs only for a positive
ivar_refine. Preserving a passive mask does not activate the cut. A live
zoom needs a separate refinement and source-selection design, including
an explicit sink seeding region and a check for contamination outside the
high-resolution region. The linked stellar, sink and feedback objects
in rar_cooling_level_d6a7f13 do not establish active star formation,
enrichment or AGN feedback in the initialization jobs.

## Optional CPU birth selection on a fixed mesh

Astra reviewed the shared threshold and the distinction between primitive
and conservative scalar storage. The new source accepts rar_birth_level
and rar_birth_cut in REFINE_PARAMS. Both default to disabled (0 and −1).
For example, 12 and 0.5 require a leaf at level 12 or finer and a tracer
fraction strictly above half. The example is a test setting. No production
threshold has been calibrated. Keep ic_refmap_fixed true and ivar_refine
zero. The restriction applies only at star and sink birth. Existing
particles can move and feed back beyond the birth region.

Use the 18-variable, three-dimensional cosmological CPU hydro layout,
channel-resolved feedback, metal in slot 6 and elements in 7–17.
Supply an independently verified tracer in 18. Sink growth requires
Bondi mode. The earlier initialization executable and legacy reader
namelist do not implement this mode. A separate live-source build and
namelist are required. No stored IC or prior output has changed.

The star candidate filter uses the primitive tracer. The sink candidate
filter compares tracer density with the cut times gas density before
candidate counting and competition. Both seed creation paths multiply
slots 7–18 by the retained gas fraction. Total metal already follows
the primitive conversion. The common AGN scalar selector carries slot
18 during Bondi growth and jet gas transfer. The passive marker never
contributes additional gas mass. Ejecta from stars have no assigned
tracer history. The marker cannot be interpreted as an exact long-term
fraction of material of high-resolution origin. Seed removal preserves
remaining gas fractions without adding an element ledger to the sink.

Run `bash tests/run_rar_birth_mask.sh` for synthetic CPU checks. The test
compiles the parameter and AGN deposition modules, the actual selector
and the option checks with small fixture modules. Full MPI star and
sink creation, restart continuity, feedback, contamination and the
impact of the threshold on galaxy selection remain to be tested.

## Separate build for the birth selector

The [Grammar build runner](tools/lcdm_g434_birth_build.sbatch) takes its
own full Git revision as the sole argument. The solver source is pinned
to 9caad93707e30ecb12ce3e29449a0a46832f3b20. The runner requests a single
CPU, 32 GiB and two hours, and checks for at least 4 GiB free. No ICs,
snapshots or simulation steps are involved. Inspect the isolated
/gpfs/kjhan/RAR_QUMOND/builds/g434_birth_JOBID directory, PAYLOAD.sha256
and physics_sources.sha256 before selecting an executable. The linked
helper routines for non-RT cooling do not activate dust or RT.

Keep the earlier d6a7f13 thermal baseline and the single-file cooling
clock comparison separate. The new revision includes changes to GRAFIC
cell indexing and particle initialization. A repeat of the reader
comparison on the new binary must precede interpreting changes in
thermal or stellar histories. Channel-resolved enrichment also needs
verified stellar yields and the appropriate SNIa runtime configuration.

On 2026-12-15 Intel MPI Fortran 2025.3.0 checked 173 source files from
the isolated make plan with -syntax-only. Generated makefile and Git
metadata units were excluded. The seven units for AMR parameters, AGN
deposition, cooling, hydro settings, star formation, sink particles and
feedback also compiled at -O0. A relocatable link resolved the birth
predicate and seed density update. Both star and sink objects referenced
the predicate. Two unrelated compiler remarks concerned an existing
USE clause and a formatted radiation table read. The 12 source and flag
checks passed against the dry-run commands. The baseline thermal binary
lacks RAR_BIRTH_MASK, RAR_COOLING_FRW_INTEGRAL and RAR_FRW_CLOCK.
The full optimized link, runtime dispatch and MPI integration remain
unverified.

## Adiabatic comparison before active sources

After the separate build and review, the reader runner accepts
`--birth-reader RUNNER_REVISION 1746560 BUILD_JOB BINARY_SHA256`.
The pinned solver 9caad93 reads the z=99 ICs with the exact effective
namelist and 60-file manifest of job 1746923. Cooling, metal, star
formation, sink creation and the new birth filter stay off. The run
requests eight CPU ranks, 256 GiB and one hour. The archived baseline
took 21 min 47 s. The output policy requires nstepmax=0, noutput=1,
aout=1.1, tout=1d100 and foutput=fbackup=1000000000. No snapshots or
backups are expected. The job checks for at least 500 GiB free and
records the absolute effective namelist path before the solve.

The [comparison](tools/lcdm_g434_birth_reader.py) requires the original
gas velocity and CDM displacement and velocity file sequence, fifteen
density records with details, the refinement history, both mesh
summaries, rank-level particle counts, nine fine clock records and the
first coarse conservation and energy line. A difference stops acceptance
and leaves birth_reader_comparison.json for investigation. A change in
MPI partitioning or printed precision can also trigger review. Matching
aggregate records cannot establish particle-by-particle registration,
spatial equality of the gas fields or the accuracy of source terms.

## Sensitivity of the birth cut to stellar recycling

The channel-resolved branch in feedback.kjhan3.f90 dispatches to
phase0_feedback. In stellar_ramses_runtime.f90, deposit_one_star
combines build_stellar_source_unew_delta and build_snia_budget_unew_delta
before updating the target row. In the 18-field layout neither increment
carries the parent star's birth marker. Slot 18 counts marked gas still
present after conversion into stars. A decrease in the fraction alone
cannot identify inflow of lower-resolution gas.

Run `bash tests/run_rar_ejecta_mask.sh` for a synthetic CPU reproduction
using both production increment builders and rar_birth_allowed. A level
12 cell starts with gas mass 10 and marked mass 6 in common units. A
unit SNII return leaves 6/11 above the example cut of 0.5. A further
1.3 from SNIa leaves 6/12.3 = 0.487805. Both the primitive star test
and conservative sink test then reject the cell. The eleven element
masses still sum to 12.3 and the metal increment is 1.55. The test
prescribes source budgets and unit volume. No stellar yield table,
particle evolution, AMR exchange or actual Group 434 history is sampled.

For a positive cut c and initial fraction f above c, an untagged
return of at least f/c − 1 times the initial gas mass suffices to
cross the strict cut in a closed cell. For the example the threshold
is 20 per cent. The test demonstrates selection sensitivity without
any low-resolution contamination. The effect on a galaxy population
remains unknown. A physical interpretation as a material origin
fraction would require carrying each star's birth fraction through
particle migration, restart and ejecta delivery. Assigning the
receiving cell's fraction to all returns would erase transport by
moving stars. Until validated, report the cut as a selection on
remaining marked gas and assess contamination independently.
