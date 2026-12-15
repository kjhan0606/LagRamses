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

## Stellar origin audit at f7865fa

Astra reviewed the proposed recycling design. The solver at the audited
revision still returns unmarked gas. The following requirements describe
a prospective CPU implementation and acceptance tests.

| Path in patch/lagRamses | Finding and required handling |
| --- | --- |
| star_formation.kjhan.f90 375–377, 441, 1023–1027 | tpp, mp0 and indtab hold time, mass and elapsed feedback progress. Preserve a separate finite donor fraction in [0,1] from the primitive row on every birth. Require zero f_w so gas debit matches stellar mass. |
| init_part.f90 194–199 and pm_commons.f90 227–231 | Allocate one double per particle slot in the enabled mode and preserve values during growth. At 32 million slots per rank and eight ranks the extra payload is 2.048 GB before growth and communication buffers. |
| particle_tree.kjhan.f90 945–960, 1058, 1081, 1209–1224, 1312–1327 | Increase particle_data_width by one on every rank. Pack and unpack after indtab, advancing both cursors. The unused nelt padding can be zero. Reused nonstellar slots must transmit zero. |
| backup_hdf5.f90 1191–1252 and restore_hdf5.f90 1930–1939, 2007–2028, 2122, 2203–2210 | Use active particle order and a versioned dataset. Require matching mode, actual rank count, length, finite values and valid particle types. Reject legacy restarts in tagged mode and tagged restarts in untagged mode. |
| init_part.f90 258–278, 2157–2164 | Binary restart and redistribution omit the additional field. Limit the initial implementation to HDF5 with unchanged rank count. |
| stellar_ramses_runtime.f90 1076, 1199–1252 | Apply the immutable birth fraction to combined returned mass once before validation and the locked commit. A rejected event must leave gas, stellar mass and age progress unchanged. |

The conservation test follows a star from a donor to a different cell.
Use two stars with distinct IDs, birth fractions 0.6 and 0.9 and receiving
cells of different composition. Force a slot permutation, capacity growth,
rank exchange and an HDF5 round trip. Compare ID to fraction after each
operation and compare the next release against uninterrupted evolution.
Include a rank with zero stars. For each release, the increase in marked
gas mass must equal the loss of stellar mass times the donor fraction.
For the earlier closed-cell example at 0.6 the expected marked mass is
6 + 0.6 × 2.3 = 7.38, giving 7.38/12.3 = 0.6. With a donor at 0.9
the same receiving cell ends at 8.07/12.3. The distinction detects an
incorrect local mixing rule. Reject missing and malformed restart data
and repeat the original untagged case with the option disabled.

The gas plus stellar marker budget applies to a closed exchange. An AGN
sink can remove marked gas and requires a separate debit for any global
budget. A passing stellar test alone cannot establish global conservation.

## Birth metallicity and the legacy comparison tables

Do not use the earlier effective SSP tables unchanged for primordial
births. In solver 9caad93, init_flow_fine.f90 lines 441–444 assign
z_ave times 0.02 and then overwrite the missing metal field with
1e-50. A nonzero z_ave alone cannot change the result. The primordial
reader supplies H and He and the mask, leaving total metal absent.
star_formation.kjhan.f90 lines 374 and 436 copy the primitive fraction
to zp. stellar_ramses_runtime.f90 line 758 passes zp to the population.
The linear-Z history lookup in stellar_yield_interpolation.f90 lines
308–327 and 346 rejects queries outside the source nodes.

Run `python3 -B provenance/tools/test_g434_yield_domain.py` from the
repository root with the RAR archive mounted. The check verified the
SHA256 values of history.nml, phase0_yields.dat and the SNIa contract
from job 1279399 against the tracked 1279381 input manifest. The
979 history entries contain 11 distinct metallicities. The test compiles
the pinned interpolation module and dependencies with gfortran, using
the two reader assignments in a scalar harness with z_ave=0.001.
The dust module supplies a compile dependency only.

| Birth metal mass fraction | Bracket status |
| --- | --- |
| 0 and 1e-50 | 3, outside grid |
| 1e-11, 1/512 and 0.03 | 0, supported |
| 0.04 | 3, outside grid |

The previous QUMOND stellar test explicitly supplied 1/512 as both
total metal and oxygen. Its success cannot demonstrate zero-Z support.
The probe tests a lookup, without evolving gas or asserting a measured
failure in Group 434. Formation, advection and enrichment can change the
actual query. The adiabatic reader remains unaffected.

For a primordial comparison, obtain a physically documented zero-Z
source history with consistent yields and terminal fates. For an
explicitly pre-enriched sensitivity run, supply total metal and individual
elements consistently in both gravity models, preserving H+He+Z=1 and
leaving the mask independent. Keep birth Z and gas abundances physical.
Do not silently clamp queries or claim primordial coverage from a
pre-enriched run. Check the upper boundary during enrichment as well.

## Oxygen-only sensitivity input

[PARSEC v2.0](https://stev.oapd.inaf.it/PARSEC/Database/PARSECv2.0_VMS/readme.html)
starts at Z=1e-11. [Heger and Woosley (2010)](https://arxiv.org/abs/0803.3161)
cover metal-free progenitors of 10–100 solar masses. The existing
[review contract](../simulation/snrt/config/g2_heger_woosley2010_popiii_candidate_contract_v1.json)
leaves the explosion and mixing choices open. Table 8 alone supplies
neither the 2–600 solar mass coverage of the mixed history nor the
required age-resolved release. No primordial yield branch was added.

Following the Astra review, use one artificial pre-enriched composition
for reader sensitivity. Hold H=0.75, set He=0.25-Z and O=Z=2^-26 with
all other heavy elements zero. The step immediately below 0.25 in
binary32 is 2^-26. A smaller 2^-30 decrement rounds away. Four GRAFIC
mass fractions in passive slots 1,2,3,6 populate hydro slots 6,7,8,11
for Z,H,He,O. The marker remains in 18. Oxygen counts toward Z once.
The stored fractions close exactly in binary64. The pinned bracket
probe returned 0 at the selected Z using all 979 history nodes.
The choice tests numerical coverage. No physical abundance pattern or
initial enrichment history follows from the floating-point spacing.
The separate primordial control has H=0.76, so differences against
that control include a change in H and He.

Run `python3 -B provenance/tools/lcdm_g434_lowz.py` for a storage estimate.
The five archived shapes require 2,726,988,960 extra bytes per run.
For future scheduled use only, ROOT --source IC_ROOT requires a fresh
run root with the pinned selected_inputs.sha256 and a fixed metal
reader effective.nml. The tool hashes all 60 inputs before staging,
creates new views, and checks every generated record against the
template header and expected binary32 values. ROOT alone repeats the
composition check and checks 195 passive read events after the solve.
No production run or active source selection is enabled. A live run
still needs a birth-Z range check, actual post-read mass accounting
and separate verification of the feedback history. Use the same
composition for both gravity prescriptions in any matched test.

### Integrated cooling reader for the low-Z test

The density reader accepts
`--clock-integrated-lowz RUNNER_REV 1746560 CLOCK_BUILD BINARY_SHA256 CONTROL_JOB`.
The control must be a completed integrated-clock thermal run with metals
disabled and the identical executable. The clock build combines reader
d6a7f13 with cooling 423a03b. The birth-capable executable is separate.
The ordinary reader settings still suppress all dumps and disable stars,
sinks, AGN, dust and radiation transport. The new mode records checksums
for all twenty generated fields and checks the five levels for identical
GRAFIC geometry across sixteen files each.

The first base-level cooling inventory follows finer-level subcycles.
The comparison checks global mass fractions at that point, and requires
identical passive masses across the base cooling call. Relative errors
in H, He, total metal and oxygen must each be at most 1e-8. The absolute
H+He+Z closure tolerance is 1e-8. Oxygen and Z must agree to 1e-10
relative and all other heavy species must be zero. The oxygen mass is
hydro slot 11. These numerical tolerances are initial diagnostic choices.
The inventory cannot exclude local errors cancelling in global sums.
The energy difference includes the metal switch and composition together.
A matched metal-enabled control with the same hydrogen abundance would
be needed to attribute a thermal difference to pre-enrichment alone.
No live-source or primordial validation follows from a passing reader.

### Matched zero-metal cooling control

Use `--clock-integrated-zeroz` with the same five arguments as
`--clock-integrated-lowz`. Both require the same completed metal-disabled
integrated control. The new zero-Z case explicitly supplies Z=O=0,
H=0.75 and He=0.25, with metal transport enabled and no star formation.
The inventory rejects even a 1e-50 fallback in either zero field.
This composition tests cooling only. The stellar yield bracket still
rejects Z=0. The old 0.76/0.24 primordial reader remains separate.

After both jobs complete, run
`python3 -B provenance/tools/lcdm_g434_lowz_pair.py ZERO_ROOT LOW_ROOT`
in scheduled analysis. The comparison verifies the two file manifests,
common executable, control and initial density, matching integrated
time intervals and all 16 cooling calls. It subtracts the two original
per-call energy budgets directly, avoiding cancellation from subtraction
of large differences relative to a third run. The zero-Z versus metal-off
leg also changes passive layout and explicit H/He, so that leg alone
cannot isolate a physical cooling effect.

In the original equilibrium branch with dust disabled,
patch/cuRamses/cooling_fine.kjhan.f90 at 423a03b lines 296–314 and
490–492 passes total Z divided by 0.02 to solve_cooling. The tabulated
branch in patch/cuRamses/cooling_module.f90 at d6a7f13 lines 609–622
scales a single metal term with that argument. The matched contrast
measures sensitivity to replacing a small helium fraction with the same
mass of oxygen at fixed hydrogen abundance. An oxygen-specific atomic
cooling rate cannot be inferred. The two staged cases together add
5,453,977,920 bytes of passive fields, excluding logs and executables.

### Hydrogen in the equilibrium cooling routine

The low-Z and zero-Z controls advect a hydrogen mass fraction of 0.75.
The pinned equilibrium path uses separate module defaults X=0.76 and
Y=0.24. In reader d6a7f13, patch/cuRamses/units.f90 sets scale_nH to
X times scale_d divided by mH. Cooling 423a03b multiplies the gas
density above the floor by scale_nH. The passive hydrogen fraction
does not enter the conversion. At fixed density the nominal ratio
to a conversion using passive hydrogen is 76/75. The argument time_max
in solve_cooling includes a second factor of X through precoeff.
At fixed proper step the corresponding ratio is (76/75)^2. Neither
ratio predicts a fractional change in cooling power. The tables also
depend on density and the net source includes heating.

The [compiled test](tools/test_g434_lowz_pair.py) combines the pinned
units routine and extracted cooling assignments with synthetic module
state. Both matched compositions and an artificial 50 per cent hydrogen
case recover the default conversion. The test also checks the total
metal argument and the squared hydrogen dependence. The paired report
checks the build revisions before recording nominal factors. The probe
does not run the full MPI executable, interpolate rates, or measure
thermal evolution. Both runs share the convention. A future calculation
using local H and He in the rates needs consistent tables and units.

## Isolating expansion after IC loading

In job 1746923 the global L12 count increased from 7,093,624 to
8,442,119 octs. The preserved-map records in rho_fine.kjhan.f90
describe rank one only. Use global level summaries for the volume
bounds. In cf884fa the fixed-map predicate retains existing children
and flag_fine subsequently expands flagged cells. An unconditional
change to nexpand also changes the initial refinement passes.

The [control patch](tools/g434_fixed_map.patch) removes only the
optional expansion during fixed-map updates with ivar_refine=0 after
initialization. The mandatory nesting buffer and subcycle checks
remain active. The production solver and the reference build stay
unchanged. From provenance/tools run bash test_g434_fixed_map.sh
and python3 -B -m unittest test_g434_birth_reader for software checks.

The [isolated build](tools/lcdm_g434_fixed_build.sbatch) takes the full
runner revision and uses one Grammar CPU, 32 GiB and two hours. Inspect
the applied diff, linked binary, compile line and checksums before a
separate reader submission. Use lcdm_g434_l12_density_reader.sbatch
with arguments --fixed-reader RUNNER_REVISION 1746560 BUILD_JOB BINARY_SHA256.
The eight-rank adiabatic reader inherits the 1746923 effective namelist
and output policy above. No dumps or backups are scheduled.

Inspect fixed_reader_comparison.json for matching IC flags, initial
oct counts, density passes and particle counts before interpreting
changes in global final counts, clocks and coarse energies. A residual
increase would require investigating mandatory nesting or other
refinement paths. Equal counts alone cannot establish fixed spatial
support, force convergence or uncontaminated galaxy formation.

### Subcycle timing of the first mesh change

In the [1746923 log](results/lcdm_g434_enclosing_z99_1746560/reader_1746923/run.log.gz)
the rank-one active cell count at level 12 changes on the visits
immediately preceding fine clocks 2, 4, 6 and 8. Each coincides with
a new level-11 support report. The intervening visits to level 12 alone
repeat the preceding count.

| Fine clock | Rank-one level-11 cells with children | Rank-one active level-12 cells |
|---:|---:|---:|
| 0 | 803549 | 6428392 |
| 2 | 842893 | 6743144 |
| 4 | 883147 | 7065176 |
| 6 | 924310 | 7394480 |
| 8 | 966386 | 7731088 |

The pinned rho_fine.kjhan.f90 reads existing children through son.
The flagged column therefore measures realized support before the next
refinement pass. The child count times eight agrees with the next
level's active count for each adjacent pair visited together. Avoid
comparing a fresh count with a stale parent from a previous subcycle.

Compare rank_one_support between the two builds alongside the global
endpoint counts. rank_one_l12_difference_vs_reference uses control
minus archived counts at each printed fine step. Inspect the clock
values separately before comparing physical epochs. Ownership changes
can affect rank-local counts. Neither local agreement nor the timing
identifies the refinement operation responsible for growth. No fixed
control run has yet established the effect of the optional buffer.

### Compiler and link parity for the fixed-map control

The archived build in /home/kjhan/BackUP/rar/build/rar_ic_density_detail_cf884fa
has 175 mpiifx compile commands and 173 linked objects. The two unlinked
objects are snrt_agn_source.o and snrt_thermochemistry.o. The normalized
command digest is 46a1381cd09ac3a5576a540ed65b3702002a99c0b1eeb3fe7cb6767ba9c570b9.
A local make dry run with the pinned Makefile, included make fragments
and placeholder source paths reproduced the digest. No compiler ran.

The [comparison](tools/lcdm_g434_build_parity.py) pins the reference
payload manifest and verifies the compiler version string. Compare
compiler arguments per output object and retain the complete link order.
Only the values of four Git and time macros in write_gitinfo.o can vary.
The [build](tools/lcdm_g434_fixed_build.sbatch) checks planned commands
before compiling and checks logged commands and the tracked diff after
compiling. The reader repeats the command comparison before startup.
Matching commands alone cannot establish identical dynamic libraries,
compiler internals or unrecorded inputs to the original build.

### Jeans pressure floor and fresh black hole seeds

Source audit at bc5a5fa. The archived Group 434 reader 1746923 has
sink and cooling disabled. The compiled parameter defaults in
patch/lagRamses/amr_parameters.jaehyun.f90 set jeans_ncells to −1
and T2_star to zero. The following calculation applies only to a future
CPU configuration with a positive jeans_ncells value.

In patch/lagRamses/sink_particle.kjhan.f90, kjhan_make_sink computes
dd_sink but leaves the assignment to d_thres commented out. The active
test compares gas density d to the Jeans density. With star formation
on, both gas and stellar density must also reach n_star/scale_nH.
The star_ratio_floor rejection is commented out. Quenching, proximity
to an existing sink, leaf status and the optional birth mask still
apply. Changing n_sink alone cannot set the Jeans threshold here.

The [floor diagnostic](tools/lcdm_g434_seed_floor.py) follows the CPU
equilibrium cooling path in patch/cuRamses/cooling_fine.kjhan.f90.
At gas density above smallr the floor uses nH = d scale_nH. The solver
restores d before converting the temperature floor to energy density.
For J = jeans_ncells and L the length used by the floor, the resulting
minimum ratio in the sink test is

    d_Jeans / d >= (J/4)^2 (L / (scale_l dx_loc))^2
                   * scale_nH * G_cgs scale_d scale_t^2 / factG.

For a fixed comoving mesh, constant hydrogen fraction and inactive
proper resolution override, scale_nH varies as a^(-3), L/scale_l
as a^(-1) and scale_d scale_t^2/factG is constant. The bound therefore
varies as a^(-5). A ratio above unity excludes birth for gas retaining
the floor regardless of density. Equality alone passes the Jeans cut.
Positive thermal excess and smallc can only increase the threshold.
Hydro changes between cooling and the seed scan can invalidate the
assumption of a retained floor. The diagnostic uses double precision
for decimal constants and does not resolve roundoff near equality.

The [synthetic checks](tools/test_g434_seed_floor.py) follow the energy
conversion, vary density, epoch and level, and bracket the critical J.
The scaling describes the current code. A numerical choice for J needs
a separate physical review of the hydrogen conversion and the factor
1/a in the length. Check actual pre-seed energy and density before
attributing an absence of seeds to the floor. No change to the solver,
the prior reader or a production pressure prescription follows here.

### Proper-length Jeans comparison for an isolated CPU build

The [candidate patch](tools/g434_jeans_proper.patch) targets the source
at d8d5153. No build script applies the patch automatically. The reference
uses adiabatic sound speed squared gamma P/rho and the smallest proper
cell width, as in [Hierarchical fragmentation in high redshift galaxies
revealed by hydrodynamical simulations](https://academic.oup.com/mnras/article/502/3/4641/6127301).
For a positive J = jeans_ncells, define

    L = max(scale_l boxlen 2^(-levelmax) / nx_loc, dr_proper in cm)
    P_floor = G (J L rho)^2 / (pi gamma).

The old floor mixes a coefficient per unit code density with a numerical
hydrogen number density. Removing the spurious scale_nH removes a factor
proportional to a^(-3). Removing the extra division of the width by a
removes another a^(-2) for one coarse cell without a proper override.
The gamma convention is an additional physical choice independent of
both unit conversions. The patch leaves the T2_star branch unchanged.

The existing seed scan uses P/rho. Retaining the scan therefore gives

    minimum d_Jeans/d = (J/4)^2 (L/(dx_loc scale_l))^2
                         * G scale_d scale_t^2 / (gamma factG).

At fixed level relative to the finest mesh and without a proper override,
the factor G scale_d scale_t^2 / factG is independent of a. A proper
override can introduce real epoch dependence. The archived diagnostic
floor_limit still describes the original executable only. Neither a
specific J nor a modified seed threshold has been selected for production.

The [compiled comparison](tools/test_g434_jeans_proper.py) uses actual
units.f90, the startup subroutine and extracted runtime statements with
synthetic module data. Both variants passed 32 combinations of expansion
factor, hydrogen fraction, density, coarse geometry and proper length
override each. The pressure agreed with the respective independent
formula within relative tolerance 1e-12. The inactive Jeans branch with
a positive T2_star also passed. Run from provenance/tools with
`python3 -B -m unittest test_g434_jeans_proper test_g434_seed_floor`.
The isolated check omits the full integrator, concurrent coefficient
updates, gas dynamics, black hole creation and feedback. A live comparison
requires separate builds and assessment of the pressure and seed criteria
at the actual mesh levels and epochs.

### Momentum and energy changes during floor enforcement

At aed478f the coarse step in patch/lagRamses/amr_step.jaehyun.f90
calls enforce_eeos_after_sink after the sink call and before the Poisson
source. The guard requires hydro and a positive floor coefficient.
The call can run with sinks disabled. The after_agn inventory precedes
seed creation and enforcement, so the AGN energy ledger alone cannot
measure the change. The composite QUMOND gas path explicitly rejects
positive jeans_ncells in poisson_commons.f90. Preserve the restriction.
The small z=49 composite cooling calculation cannot serve as a live
floor comparison. Use the ordinary CPU AMR branch for a first comparison.

The [optional ledger](tools/g434_jeans_ledger.patch) applies to either
CPU cooling source in the paired comparison. RAR_JEANS_LEDGER=1 writes
one RAR_JEANS_V1 line per rank and level per enforcement call. Columns
after the label give rank, coarse step, level, floor count, Mach count,
scale factor and five volume-weighted sums in code units.

1. Momentum magnitude removed by the floor, summed over individual leaves.
2. Net total energy added by the floor.
3. Kinetic energy converted to internal energy by the floor.
4. Momentum magnitude removed by the Mach cap.
5. Kinetic energy converted to internal energy by the Mach cap.

For hydro with NENER=0, no magnetic fields and positive gas density above
smallr, both operations rescale momentum along the initial direction.
The sum of removed magnitudes therefore bounds the norm of the total
momentum change even under cancellation. The sum carries no radius or
direction information. Measuring an actual rotation curve bias requires
spatially resolved pre/post velocities and a common centre and axis.
The existing dE_th message counts the thermal deficit before correction.
The deficit includes kinetic conversion and any net addition, and lacks
the per-level volume weighting required for an AMR energy budget.

The [one-oct regression](tools/test_g434_jeans_ledger.py) compiles the
full enforcement subroutine with the production AMR indexing header.
Two equal unit-density cells at opposite radii start with tangential
momenta −2 and +2, total energy density 2.5 and floor energy density 1.
Both keep total energy and reach momentum magnitudes sqrt(3). Net vector
momentum remains zero for the pair, while angular momentum about the
ring axis falls by 13.4 percent at fixed radii. A separate leaf with
energy density 0.25 gains 0.75, or 0.09375 after volume weighting.
A high Mach leaf tests the separate cap and a covered cell stays unchanged.
The printed state agrees with the original routine for either ledger
switch. The fixture prescribes the floor coefficient and cannot measure
the effect of changing the Jeans formula on real galaxies. No production
binary includes the ledger as a result of the test.

### Paired CPU build before the live floor test

The [Grammar build](tools/lcdm_g434_jeans_build.sbatch) takes one full
runner revision and reserves one CPU, 32 GiB and four hours for sequential
builds in separate source directories. Require 8 GiB free. No IC reads,
solver launches, checkpoints or snapshots. Both variants use 9caad93 and
the identical optional enforcement ledger. Only the proper variant receives
the pressure patch. The build checks each tracked diff after compilation.

The [comparison](tools/lcdm_g434_jeans_pair.py) reverses both patches and
checks the cooling sources byte for byte. Dry runs with the pinned Makefile,
include fragments and placeholder sources matched the 1746923 command digest
for both variants. The runner also requires the same digest for the actual
compiler and linker logs. Both cooling objects and both binaries must differ.
The build marker certifies compilation only. Retain the job ID, comparison
manifest and binary hashes for separate runtime approval. Verify the effective
input uses the ordinary CPU AMR branch, explicit Jeans settings and no dust
or radiation transport. The small composite QUMOND runner remains ineligible.

### Can the Group 434 mesh separate the pilot rings at redshift zero?

The [initialization](results/lcdm_g434_enclosing_z99_1746560/reader_1746923/effective.nml)
ends at level 12. The [box](results/lcdm_g434_enclosing_z99_1746560/reader_1746923/density_floor_summary.json)
has comoving side 25/0.6736 Mpc. At scale factor one a cell spans
25000/(0.6736 times 2^level) kpc. The small proper cell at redshift
99 does not persist at a fixed level. Use the seven
[DDO 154 radii](results/ddo154_force_grid_1749741/profile.json)
from 2.3504 to 5.8759 kpc as a physical sampling example only.
Both six-ring contrasts use consecutive radii spaced by 0.58759 kpc.

| Level | Width at z=0 (kpc) | Geometric implication for either six-ring contrast |
| ---: | ---: | --- |
| 12 | 9.061 | Impossible to separate on a common ray |
| 14 | 2.265 | Impossible even for favourable orientation |
| 15 | 1.133 | First level surviving the necessary bound |
| 16 | 0.566 | Cell diagonal still exceeds the spacing |
| 17 | 0.283 | Diagonal below the spacing if all samples reach L17 |

For six distinct leaves along one ray, at least five finest-grid
planes must be crossed. Count crossings in each direction separately.
Two crossings along one axis require a projected span strictly larger
than one cell for half-open cells. The least demanding distribution
is 2,2,1. The full span must therefore exceed sqrt(2) cell widths.
Here the span is 2.938 kpc, below sqrt(2) times the L14 width.
A coarser AMR leaf can only merge samples. For seven consecutive
rings the corresponding distribution is 2,2,2. The span of 3.526 kpc
also excludes L14. The argument assumes direct native leaf sampling
at common azimuths. Interpolation can produce distinct values without
providing independent native support.

The [pair analysis](tools/rar_zoom_equal_gbar.py) applies the crossing
bound to every consecutive subset of at least five selected radii.
The upper limit for the sufficient width uses the smallest adjacent
spacing, including the centre, divided by sqrt(3). Null level results
mean the requested bound exceeds the reader range through L22.
Use actual leaf identities to assess intermediate cases. The diagonal
condition only prevents sharing a leaf between distinct rings and
the centre. Force convergence, clean particle sampling and the
million-particle target require independent measurements. Keep the
L12 IC hierarchy distinct from later adaptive refinement. No change
to the reader or production namelist follows from the example.

### First live pressure comparison on the ordinary AMR branch

After a separate runtime approval, the [step runner](tools/lcdm_g434_jeans_step.sbatch)
takes a full runner commit, an approved paired build job number and the
SHA256 of comparison.sha256 from the reviewed build. Verify both binaries
and source manifests before staging. One CPU, 8 GiB, 30 minutes and 1 GiB
of free space cover the two sequential runs. No full outputs or backups
are scheduled. Both absolute effective namelist paths go into output_policy.txt.

Use the 18 GRAFIC files from 1607453 with their archived checksums.
The [preparation and audit](tools/lcdm_g434_jeans_step.py) changes only
jeans_ncells from zero to four in the archived Newtonian input. Both
runs turn on the integrated FRW clock and the thermal and enforcement
summaries. This synthetic baryon-only box at z=49 has primordial gas,
background heating and cooling, no CDM, stars, metals, sinks, AGN, dust
or radiation transport. J=4 exercises the numerical operator only.

Compare proper minus legacy on the first enforcement at equal a before
the first coarse advance. The pressure correction follows the optional
sink creation call. The ledger cannot establish eligibility at an earlier
seed scan. The solver checks nstepmax inside update_time, so a final
enforcement can precede termination without a subsequent cooling call.
Retain any such step-2 record separately. Check the two completed cooling
cycles, coarse conservation lines and proper times. Report subsequent
epochs separately because adaptive steps can differ. The experiment
neither measures galaxy rotation nor demonstrates live black hole growth.

### AGN jets and the local birth threshold

The synthetic test in [run_rar_birth_mask.sh](../tests/run_rar_birth_mask.sh)
uses the production scalar selector, donor withdrawal, load packing and
unpacking, bipolar geometry, jet increments and receiver deposition.
A donor with mass eight supplies two units after the withdrawal cap.
Each lobe transfers one unit to a different receiver. The L13 and L12
receivers have volumes one and eight. Both meet the example L12 minimum.
The threshold is strictly above 0.5 for both star and sink selection.

| Donor fraction | Initial receiver fraction | Receiver masses | Final L13 | Final L12 |
|---:|---:|---:|---:|---:|
| 0.75 | 0.375 | 1, 8 | 0.562500 | 0.416667 |
| 0.25 | 0.625 | 1, 8 | 0.437500 | 0.583333 |
| 0.75 | 0.375 | 1, 1 | 0.562500 | 0.562500 |

For pre-existing mass M and incoming mass m the new fraction is
(M f_cell + m f_jet)/(M+m). Equal initial masses remove the difference
between levels. With equal density, the smaller receiver changes eligibility
in both directions. L11 remains excluded. A transported marker alone
therefore cannot certify local CDM particle purity after AGN feedback.
Compare the independent particle census at the same physical radii.

All 18 volume-integrated fields close to 1e-13 in code units after adding
the prescribed jet energy. Each receiver gains 0.125 oxygen mass, also
recorded in total metals. The marker contributes no additional gas mass.
This is a three-cell operator check with prescribed loading and spin.
It contains no MPI exchange, live seed formation, accretion history,
stellar yield calculation or measurement of the frequency of cut crossings
in a galaxy. No production threshold is selected.

### Comparing transported gas and particle contamination on one disc

For an evolved fixed-map run, supply --birth-log RUN/run.log to
lcdm_zoom_halo_particles.py with --ic-reader, --annulus-edges-kpc,
--disc-normal and --half-height-kpc. Use physical kpc and the same
catalogue centre and epoch as the rotation analysis. The log must
contain exactly one slot-18 RAR_BIRTH_MASK record. Its SHA256 identifies
the supplied file. Pair it with the snapshot through the run manifest,
since the marker record alone cannot identify a snapshot. The adiabatic
reader 1746923 does not activate this mode.

Each disc_annuli row now optionally includes gas_marker. Assign each
terminal cell by its centre, using periodic displacements, the same
half-open radial bins and inclusive height limits as the particle census.
Integrate the stored densities with cell volumes. Report the largest
sampled leaf width to assess bin-edge sensitivity. Empty gas bins have
null fractions. Report the gas mass fractions above the strict tracer cut,
at or above minimum level, and satisfying both conditions. Retain raw
values outside [0,1] and flag their gas mass fraction separately. These
are two selection conditions only. Actual births also require the other
physical and numerical criteria of the active model.

Use coarser_fraction_of_cdm_mass for local particle contamination.
Gas marker transport and this particle fraction have different
denominators. Neither measures the force due to exterior particles.
Use the full and coarse-removed force reconstructions for that sensitivity.

### Separating particle resolution from cooling holdback in Group 434

The [parent estimate](results/lcdm_photometric_l12_inputs_1578517/preparation.json)
gives 24,891 solar masses per L12 CDM particle and 5.47 million particles
inside R200c assuming unchanged total mass, full coverage and cosmic CDM
fraction. The [z99 initialization](results/lcdm_g434_enclosing_z99_1746560/reader_1746923/reader_density_check.json)
counts 56,748,992 L12 leaves across the zoom. Neither count measures final
halo membership. The [reader](results/lcdm_g434_enclosing_z99_1746560/reader_1746923/effective.nml)
uses fixed IC support, negative m_refine, no cooling and levelmax=12.
Do not use the reader as an adaptive production template.

For the candidate cooling source 9caad93707e30ecb12ce3e29449a0a46832f3b20,
bin/Makefile searches patch/lagRamses first. The archived 1746923 build
also links flag_utils.kjhan, rho_fine.kjhan and init_time.kjhan from
that directory. init_time counts five consecutive GRAFIC inputs starting
at L8. The highest particle level is 12 even if the AMR cap increases.
For cosmological cooling with q_refine_holdback enabled, nlevel_collapse=0
and no void floors, flag_utils tests the **parent** level p before
ordinary refinement. Parents through L12 bypass the time gate. Above
L12 a child can be requested only when a >= 4^(1/3) times 2^(p-levelmax).
The default dr_proper=0 leaves the mass threshold unchanged.

| Requested child | Earliest a for cap 17 | Earliest a for cap 18 |
|---|---:|---:|
| 13 | ungated | ungated |
| 14 | 0.099213 | 0.049606 |
| 15 | 0.198425 | 0.099213 |
| 16 | 0.396850 | 0.198425 |
| 17 | 0.793701 | 0.396850 |
| 18 | unavailable | 0.793701 |

At z=1 ordinary refinement can reach L16 or L17 respectively, with
proper widths 0.283 or 0.142 kpc at the cap allowed by the time gate.
Raising levelmax changes the previous refinement history even on common
levels. Compare the two evolved systems as a combined history and
resolution test. Use a common frozen mass distribution for a separate
force discretization test. Record the actual leaf widths at each ring
and the first activation epoch per level before interpreting a change
in rotation speed. An open gate does not force refinement.

In particular, the adaptive branch needs an evolving map. In rho_fine,
positive ivar_refine gates the gas contribution by the transported
fraction. The dark particle contribution has a separate strict upper
mass cut. Excluding L11 while keeping L12 requires m12 < mass_cut_refine
<= m11 in code units. The cut changes the refinement score, not the
gravitating mass. Inspect the marker initialization, particle census
and actual map flags before adopting any production threshold.

[Schedule](tools/lcdm_g434_holdback.py) and [predicate comparison](tools/test_g434_holdback.py)
use synthetic epochs. The test compiles only the extracted Fortran
condition and checks 264 combinations including both sides of each
boundary. No hydro evolution or AMR coverage measurement is implied.

### First adaptive child above the Group 434 input mesh

[Matched startup preparation](tools/lcdm_g434_adaptive_start.py) uses
the enclosing z99 reader 1746923 as a count reference. At revision
9caad93707e30ecb12ce3e29449a0a46832f3b20 the linked cuRamses
init_refine exits the input loop at the first blank directory. The
second refinement pass returns immediately for GRAFIC. The lagRamses
particle reader skips blank inputs and seeds only leaves. Keep exactly
five input directories, mapped to levels 8 through 12. A fictitious
sixth input could change both particle seeding and mass_sph.

The proposed test raises both caps to 13. Call prepare(root, source)
in an empty job directory with the MUSIC parent containing ics.
The two decks share primordial H and He, zero initial metals, marker
slot 18, no cooling, no star or sink formation, no dust or radiation,
and the archived suppressed output clocks. The fixed case reads
ic_refmap. The adaptive case uses marker > 0.5, m_refine=8 and a
particle cut twice the finest CDM mass in code units. The initial
map reader truncates the input to an integer. Equality with the
marker criterion therefore requires appropriate input values, e.g.
binary masks. During evolution the density and particle criteria
replace the initial flag. These thresholds are diagnostic choices.
At revision 9caad93 the RAR birth selector required fixed mode.
Do not activate adaptive star or sink production from these decks.

Set RAR_AMR_MAP_DIAGNOSTICS=1. After both runs compare_start checks
the mode, passive reads, initial grids and rank totals. Require the
same counts as the reference at particle seeding, before any evolution.
The 75,559,226 initial CDM particles include 56,748,992 at L12 across
the entire zoom. The expected total CDM mass is 0.8434866693 in unit
box mass. The mass follows from the leaf volumes and header densities,
not an integration of evolved particles. Matching counts do not prove
identical coordinates, velocities or a common Lagrangian selection.
A later L13 child does not add CDM particles. The map trace is local
to rank one. Check global coverage, solver convergence, resource use
and zero dumps separately before accepting the first step.

[Paired startup runner](tools/lcdm_g434_adaptive_start.sbatch) takes
the full runner Git revision, the completed g434_birth build number
and the reviewed SHA256 of the build's PAYLOAD.sha256. The two runs
execute serially on eight Grammar tasks in one 256 GiB, two-hour
allocation. The driver checks the executable, compiler and link inputs,
the 60 original IC digests and the effective headers with two extra
primordial fields at each input level. Each run writes its own
effective.nml under runs/g434_start13_JOBID/{fixed,adaptive}.
The suppression schedule uses noutput=1, aout=1.1, tout=1d100,
foutput=fbackup=1000000000 and nstepmax=0. Expect zero dumps, with
500 GiB minimum free space including contingency. Preserve any
unexpected outputs for inspection. No particle trajectories or
post-step snapshots are collected.

[Log analysis](tools/lcdm_g434_startup_audit.py) checks the reference
census before proceeding to the second case, rejects failed gravity
solves and reports final grid counts, clock records, conservation
diagnostics and density corrections. A zero L13 count is an allowed
outcome. Inspect both audit.json files before deciding whether the
adaptive mask is usable. The test cannot validate stellar birth,
cooling, late-time force resolution or particle membership in the halo.

### Particle positions and velocities in the paired startup

The paired startup now requires the optional --phase argument after
the full revision in lcdm_g434_birth_build.sbatch. The ordinary build
continues to use the unchanged source. Only the isolated diagnostic
checkout receives [the GRAFIC patch](tools/g434_phase.patch).
The runner verifies the patch, the build manifest and the recovered
original init_part source after reversing the patch in a private copy.

Before the MPI exchange and immediately after redistribution, each rank
reports the count, number of invalid records and two sums over complete
(x,y,z,vx,vy,vz,m) records. The inputs are wrapped unit-box coordinates,
scaled velocities and positive CDM masses in double precision. The
[diagnostic](tools/lcdm_g434_phase_check.py) ignores generated particle
IDs and rank order. Each polynomial folds four unsigned 16-bit pieces
per field. Squaring modulo a prime before summation couples the fields
in one record. Residues below 2^31 yield squares below 2^62 and a
32-million-particle local sum below 2^56. Global sums use Python integers.

The fixed and adaptive runs must match before accepting the comparison.
A mismatch can also reflect floating-point differences. Matching sums
are a collision-prone consistency check, not a proof of identical phase
space. A common GRAFIC registration error could survive both comparisons.
No full particle lists are written. The synthetic test compiles the
diagnostic alone and checks reordering, a velocity swap, a one-ULP position
change, an invalid coordinate and simulated rank reassignment. Actual
MPI redistribution remains to be tested on Grammar.

### Relative registration on the periodic parent

Before either L13 startup case, the runner checks the ten L8 field
hashes from reader 1746923 and writes registration.json once. The
[vector diagnostic](tools/lcdm_g434_registration.py) reads the gas
contrast, CDM displacement, CDM velocity and gas velocity. It uses
the same periodic modes and seven shells as the signed scalar test.
No additional lagRamses run or snapshot is required.

For each vector v, measure the fraction of its Fourier power
perpendicular to k with the real FFT multiplicities. For registration
fit the principal phase of (−i k·v) times the conjugate gas contrast
to −k·Δx. Weight by cross amplitude times multiplicity and express Δx
in parent cells along x, y and z. A positive offset corresponds to
moving the vector field toward increasing coordinate. Compare the
weighted phase cosine before and after this fitted shift. The fit
does not change any input. Inspect the weight at absolute phase
at least π/2 and the design condition before interpreting the slope.
A sign reversal or wrapped phase can invalidate the translation
interpretation. The test assumes a positive longitudinal response
relative to the gas contrast.

The [synthetic checks](tools/test_g434_registration.py) recover
one-cell shifts in all three axes from Fortran records and a smaller
three-axis translation with positive cross power. A divergence-free
addition carrying half the vector power leaves the scalar test
unchanged. A common translation of every field remains invisible.
Finite-difference gradients can contribute transverse power relative
to continuum k. The output is diagnostic and supplies no automatic
physical acceptance threshold. It cannot validate absolute placement
against the parent halo or the refined subvolume. The MPI particle
signature separately tests redistribution after reading the fields.

### Independent check against the halo-selection parent

The paired startup also reads the three level-8 displacement fields
from the exact initial-condition directory linked as ic by Grammar
run 1271100. The run preserved the checksums of job 1269226. The
runner verifies the manifest digest, link destination and individual
files. The historical one-fluid files use the name ic_posc for
total-matter displacements. This reference differs from the uniform
two-fluid comparison used in the earlier z49 geometry audit.

Recover the z49 parent density proxy as minus the displacement
divergence. Form the Fourier cross product of z99 gas contrast
with the conjugate proxy and divide each nonzero product by its
magnitude. Transform the retained modes (1 ≤ |n| < 64) back to
the periodic 256³ lattice. The strongest signed peak gives the
integer displacement from the parent to the zoom, including the
MUSIC domain shift. The search uses no expected location. Compare
its result in x, y, z order modulo 256 with the archived geometry
(−50, 119, 10). A mismatch or tied peak stops the runner before
either RAMSES launch and preserves registration.json. The tie
tolerance of 1e-12 in mean phase cosine is numerical.

The per-shell vector fits against the DMO proxy use the declared
shift even if the search disagrees. They diagnose smaller offsets
relative to the external reference. Different epochs and transfer
amplitudes preclude interpreting the comparison as a growth test.
The common-phase assumption applies to these large-scale modes.
It cannot establish that the refined cells trace the final halo.
The synthetic tests exercise the sign, axis order, periodic wrapping,
positive scale-dependent gains, and a nonunique single-mode peak.
No measurement of the actual DMO-to-zoom shift is reported here.

### Registration of the nine z99 vector components

The paired L13 runner tests each level-8 component of the CDM
displacement, CDM velocity and gas velocity before either startup.
For component j use the phase of -i k_j v_j relative to the gas
contrast. A positive longitudinal response gives the gas phase for
every nonzero k_j. Modes on the perpendicular plane have zero weight.
Search the full periodic lattice independently for each component
with the same signed phase correlation used for the DMO parent.
Record nine peaks, runners-up, residuals and mode counts under
component_offsets in registration.json. A tied peak or any nonzero
integer shift stops both starts. Missing phase support fails the check.

The component test can isolate a misplaced field even if the summed
divergence retains the correct peak. A common translation still needs
the external DMO reference. Neither check measures the growth amplitude,
the registration of refined patches or the accuracy of later forces.
The synthetic fixture moves only the y component by minus five cells
in x modulo the box and leaves the other two components unchanged.
Archived reader job 1746923 predates the component test.

### Standalone phase check before allocating the L13 startup

On Grammar, lcdm_g434_registration.sbatch accepts a full Git revision
and requests one CPU and 4 GiB for ten minutes. The standalone job
and the paired startup invoke the same lcdm_g434_registration.sh.
Both verify the pinned geometry, input manifests and all 13 field
checksums before reading the modes and recheck the fields after a
successful comparison. No binary build or RAMSES run is needed for
the standalone check. The job writes a small registration.json and
verification records in a new analysis/g434_reg_JOBID directory.

Require COMPLETE, no FAILED, a valid artifacts.sha256, agreement
with the parent and all nine components aligned. Inspect shell
phase residuals and transverse fractions separately. Success does
not waive the repeated checks in the paired startup and does not
verify the refined patches or the spatial distribution of the halo
at the final epoch.

### Live pressure comparison after job 1751368

The original z49 setup reached the cooling iteration limit. The current
runner also sets courant_factor to 0.004 for both variants. The verified
[paired run](results/g434_jeans_1751336/README.md) reached two cooling
updates for each case. The revised coefficient reduced the added energy
but left the first scalar momentum loss unchanged. Compare only the
initial enforcement because the physical timesteps subsequently diverged.

### Frame dependence of the pressure operation

After job 1751376, Astra 6.3 recommended a boost test at fixed pressure
coefficient and a separate Mach-cap control. The diagnostic patch lives
only in isolated CPU builds. No default production solver has changed.

The [pair test](tools/test_g434_jeans_boost.py) extracts the active CPU
routine and assigns equal unit densities, internal energy 0.5 and a floor
of 1. Two cells at opposite positions have tangential velocities U ± 2.
We set total energy from the boosted velocities for each U. In the
absence of the Mach cap the original floor maps each velocity v to
sign(v) sqrt(max(0,v² − 1)). The relative speed divided by four also
gives the fraction of the original angular momentum about the centre
of mass. The original and proper variants give the same response.

| Absolute boost in code units | Relative speed after / before | Percent |
|---:|---:|---:|
| 0 | sqrt(3)/2 | 86.60 |
| 1 | sqrt(2)/2 | 70.71 |
| 2 | sqrt(15)/4 | 96.82 |
| 3 | sqrt(24)/4 | 122.47 |

At U = 3 the two speeds change from 1 and 5 to 0 and sqrt(24).
The sum of the local momentum magnitudes falls while the difference
in velocities grows. A scalar momentum loss alone cannot determine
even the sign of the rotation bias. The coefficient correction alone cannot change the mapping
at a fixed floor. The test measures a single local update in code units.

The [thermal control](tools/g434_jeans_thermal.patch) adds the missing
internal energy to total energy while preserving momentum. Both cells
retain the full relative speed for all seven integer boosts from −3 to
3. The total energy increase for the pair is one before multiplying
by cell volume. This explicit numerical support has an energy cost.
The [ledger test](tools/test_g434_jeans_ledger.py) separately verifies
the unchanged Mach limiter, which can still remove momentum.

Use the optional --thermal argument to the paired build to compare
proper and thermal at the same coefficient. The step runner requires
the archived patch and digests. At the initial epoch the new total
energy source must equal the original net input plus thermalized kinetic
energy on each level. Later times may diverge. The test cannot establish
galaxy-scale angular momentum retention, AGN behaviour or GPU parity.

### Rotation estimator with eight azimuths

The [ring regression](tools/test_g434_jeans_rotation.py) passes eight
synthetic Euler states through the compiled local CPU routine. The test
assigns azimuths spaced by 45 degrees to eight otherwise independent
leaves. Repeating the same pattern at three radii supplies the radial
stencil for gas_rings. The input tangential speed is two in code units.
The estimator removes the known Cartesian systemic velocity. The
unmodified input returns the same rotation at every tested boost.

| Boost | Original enforcement at proper coefficient, speed ratio | Squared speed ratio | Thermal control speed ratio |
|---:|---:|---:|---:|
| 0 | 0.86603 | 0.75000 | 1 |
| 1 | 0.83513 | 0.69744 | 1 |
| 2 | 0.94221 | 0.88776 | 1 |
| 3 | 1.03603 | 1.07336 | 1 |

The squared ratio measures the change in the streaming proxy
(mean azimuthal speed)²/R at fixed R. Gravity stays fixed by
construction. A spatially resolved gas disc can respond to extra
thermal energy through pressure gradients and cooling. The local
operation and the sampling test cannot predict the size of a bias
in a simulated galaxy.

## Adaptive birth selection, 15 December 2026

Astra advised testing the spatial restriction on star and sink creation
before combining it with zoom evolution. The existing selector and
ejecta tests provide independent checks on threshold equality and
dilution. Revision 69e00e5 uses the same selector for both creation
paths when the RAR mask is active. The ordinary stellar refinement
cut still applies outside RAR mode.

Build with lcdm_g434_birth_build.sbatch <full-revision> --adaptive.
Grammar build 1751952 passed payload and source checks. The opt-in
rar_adaptive_birth path requires fresh CPU GRAFIC CDM inputs, a
transported marker in slot 18, var_cut_refine=0.5, a birth cut in
[0.5,1), and a birth level at least as high as the finest input.
Parent refinement thresholds must be finite and positive. The
particle cut must exceed the finest CDM mass and be at most eight
times that mass. Use the tested chemistry layout, channel-resolved
feedback and Bondi mode if sinks are enabled.

The ejecta test reaches a marker fraction of 0.487804878 after two
returns. Ejecta do not carry the marker. Its value controls local
eligibility and cannot measure the purity of the initial particle
population. The current stellar tables start at Z=1e-11. Group 434
uses Z=1e-50. Resolve the stellar population model at primordial
abundance before enabling production. The synthetic test below uses
Z=1/512 and exercises only stellar feedback.

Grammar 1751979 and 1752004 each used one core, 8 GiB and a 15-minute
limit. Both started at z=49 with L3 and L4 GRAFIC inputs and an L5 cap.
No L5 refinement was required. The central marker was 0.625. The two
decks differed only in the birth threshold. Sinks, AGN, dust and
radiative transfer were disabled. Both decks set nstepmax=2,
noutput=1, aout=1.1, tout=1e100 and foutput=fbackup=1000000000.
There were zero snapshots and backups. The effective decks are under
/gpfs/kjhan/RAR_QUMOND/runs/g434_birth_pilot_1752004/{allow,block}/effective.nml.

With cooling_varmax=256, the permissive case exhausted the cooling
iteration budget at iteration 501 in three cells. The archived logs
retain this failure. At the default of 4 both runs completed in job
1752004. The 0.5 threshold produced 75 births and 38 stellar returns
with 11 element records per return. The 0.75 threshold produced none.
Grammar 1752039 ran the audit at 6056055 on the verified original
logs. The paired gas plus star mass differences after cooling were
+1.67e-16 and -4.16e-16 in box mass units. The stellar mass also
matched births less returned mass. This checks the paired mass
budget over two steps only. It does not establish thermal convergence,
changing mesh topology, or the accuracy of a galaxy rotation curve.
See results/g434_birth_pilot_1752004/balance.json.

## First return at the metallicity boundary

Grammar job 1752049 ran four two-step synthetic z=49 tests with
build 1751952 and runner 76f10d1. The actual decks under
/gpfs/kjhan/RAR_QUMOND/runs/g434_birth_domain_1752049/
were low/allow/effective.nml, low/block/effective.nml,
zero/allow/effective.nml and missing/allow/effective.nml.
The preparation list also includes two unused block templates.
The decks matched the prior pilot byte for byte. The job used one
core and 8 GiB with a 15-minute limit. No dumps or backups were
scheduled or produced. Available space was 192545749467136 bytes.

| Input | First births | First stellar source evaluation |
| --- | ---: | --- |
| Z=O=2^-26, H=0.75 | 38 | 38 returns and 75 births over both steps |
| Same, birth cut 0.75 | 0 | No sources |
| Z=O=0, H=0.75 | 38 | Failed, exit 53 |
| Absent total Z, H=0.76 | 38 | Failed, exit 53 |

Both negative controls logged high-mass previous cumulative channel 1
status 3, source error 3 and feedback error 53 before any return.
The birth records retain 0 and approximately 1e-50 respectively.
Batch success means the expected failures were observed. The low-Z
pair agreed in total baryonic mass to 7.22e-16 box mass units.
No initial metallicity was clipped. A synthetic oxygen abundance
does not establish physical primordial yields.

Job 1752064 reproduced report.json with the stricter rejection checks
and tested the admission rule on the four actual decks. The positive
pilot now checks all total-Z planes against the staged history before
launch. The deliberate rejection experiment stays separate. Apply
lcdm_g434_birth_preflight.py to each effective deck directory with
the same passive layout before future live-source runs. The checker
assumes the pinned reader and slot 1 for Z. It does not cover changes
during evolution. Retain runtime checks. Group 434 with primordial
births requires a physically supported zero-metallicity history.
