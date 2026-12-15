# Native common-time evolving gas implementation

This is the reviewed direct gas-coupling step, not another static field proxy.
Source e61e7f8 adds explicit RAR_QUMOND_COMPOSITE_EVOLVE, requiring native
publication/history, nonstatic serial CPU periodic gas, fixed two levels,
common timestep, no cosmology/particles/stars/sinks/cooling/chemistry/RT/SGS/
pressure-fix/eEOS/restart/remapping. Dust/RT remain off in the isolated build.
The original default and frozen-source modes retain their existing operation.
These restrictions describe first activation; eventual full source modules,
MPI/regrid/restart and declared cosmological IC/model are still required.

The compiled outer cuRamses driver configures the flag after initial mesh
construction and before the main loop. Runtime refine/flag/remap/defrag paths
are bypassed, while lower-level restriction and ghost bookkeeping continue.
Every native history entry checks exact stored grid/cell/son identity.
Legacy rho_fine is skipped only in evolving composite mode. At coarse entry,
covered gas and ghosts are refreshed, actual physical gas density supplies the
native source, both gravity stages publish before CFL/flux consumers, and
rho_max uses physical source density rather than phantom density. newdt_fine
runs exactly once per active level. All dtnew entries receive the same minimum
of these CFL/free-fall candidates, an explicit conservative acceleration bound,
and optional positive RAR_QUMOND_EVOLVE_DT cap.

The old complete hierarchy force is held through recursive Godunov transport.
Parent unew is initialized before fine descent and never reset after fine
reverse fluxes. Existing gravity prediction and set_uold's old-density HALF
source are retained. No explicit initial kick or legacy pre-solve correction
is applied. After all levels transport/commit, covered gas is restricted, raw
leaf states are validated before any density floor, both native stages solve
from the new density, and only physical leaves receive the new-force half
source through synchydrofine1. Conserved fields are then restricted again and
all gas/gravity ghosts refreshed. The single deepest update_time remains;
end-phase assertions require one common clock advance and unchanged dt.

The complete endpoint field is reused next step only after checking its time,
exact gas source and hierarchy. The coarse counter may be explicitly rebased,
without rotating prior N/Q physical-time histories again. Optional exports
record each newly solved source epoch, not repeated cache reuse. Optional
per-leaf old/new half-source records retain density source/receiver, force,
halfdt and actual before/after momentum/energy. This checks the defined kinetic
work exchange, not a conserved gas-plus-QUMOND field energy or zero self-force.

Initial build1275956 failed because the hydro Courant parameter was omitted
from the module import. Correction b45ff50 compiled in build1275970 (3m14s).
Its first execution1275971 failed before initialization: the compiled cuRamses
reader does not accept the generic hydro condinit_kind selector. Correction
8297489 introduces hydro_initial_condition in the actual lagRamses parameter/
reader and cuRamses initializer, and removes the unused generic initializer
change. The explicit rar_periodic_wave IC is rho=1+0.1cos(2pi*x)+0.05sin(2pi*y),
with region-specified constant pressure and velocity. Default selector region
preserves existing behavior. Failed source/build/run records are retained.
Only our superseded dependency-waiting wrappers1275969/1275978 were cancelled;
no running science job or unrelated queue was cancelled.

Build1275982 uses clean numerical source8297489. Dependent bounded execution
1275983 has Newtonian/QUMOND six steps at dt cap2e-4, and QUMOND twelve steps at
cap1e-4, targeting common endpoint0.0012. Two fixed levels4/5 and spherical
refinement radius0.25 place moving smooth gas across the interface. Each case
expects two snapshots at midpoint/endpoint (foutput3/3/6), with noutput1,
aout1.1,tout1e100,fbackup1e9. Six dumps have a100663296-byte upper estimate;
512MiB includes epoch/kick exports and1GiB additional free-space margin is
required. Explicit effective namelist paths and source/binary/output hashes
are retained in /gpfs/kjhan/RAR_QUMOND/runs/rar_evolving_gas_JOB/CASE.

Dependent audit1275984 checks all completed physical source epochs, actual gas
mass, source clocks, topology, half-source densities/forces/work increments,
matched initial states and common-time half-dt replay. Six saved snapshots
receive independent native source/Poisson/phantom/force/publication and positive
state reconstruction checks. Execution1275983 completed in15s and audit1275984 in8s. Its full artifact manifest verifies, as do all three execution input/output manifests; each source identity is8297489. Earlier b45ff50 regression1275979 and audits1275985/1275986 completed. Updated-source regression1275999 completed in18s and audits1276001/1276002 in4s/6s; their artifact manifests are checked separately below.


## Measured evolving-gas acceptance

All three cases contain5384 physical leaves on an unchanged native hierarchy.
Newtonian and QUMOND6-step runs and the12-half-step QUMOND replay reach0.0012,
with source/field and saved times matching to floating-point roundoff. Density
relative changes are1.2632548187546246e-4 (N),1.2515126068576821e-4 (Q),
1.2514204616608022e-4 (Q half). Maximum relative gas-mass residual is
2.220446049250313e-16 across all exported source epochs. The maximum per-leaf
momentum-source residual is5.739156437416237e-17 and energy/kinetic-work
residual6.017677811132396e-16 code units. Old-half output and new-half input
states join exactly: no unrecorded intermediate gas change is detected.

Halving dt changes final density/momentum/energy by relative L2
7.825616039111481e-8 /1.2999454123135646e-7 /2.3793576668430788e-8. This is a
same-endpoint replay, not a measured temporal order or long-term accuracy proof.
Newtonian versus QUMOND final density/momentum/energy differences are
3.997569344021054e-6 /0.004394320052256419 /0.00012020791654201173. These are
physical-model responses within this short smooth fixture, not an RAR result.

All six saved midpoint/endpoint checks independently reconstruct the native
operator and source from actual moving-gas snapshots, require positive finite
gas/internal energy, match published leaf fields and covered restrictions, and
pass both true residual bounds1e-9. Example QUMOND endpoint N/Q residuals are
9.068301637482354e-10 /9.740708267650551e-10; phantom/force relative differences
6.308104057421056e-16 /6.749515193363363e-17; saved density/source difference
exactly zero. Snapshot gas momentum is nonzero as intended; unchanged gas energy
is not asserted. The source-state verifier distinguishes fixed and evolving
modes explicitly. Compact results are recorded in
rar_qumond_evolving_gas_result_1275984.json; full provenance stays under
/gpfs/kjhan/RAR_QUMOND/audits/rar_evolving_gas_1275984.

This closes the first actual evolving-gas coupling within the reviewed fixed
serial hierarchy. It is not implementation of particle force coupling, stellar/
AGN source placement, cooling/metals, MPI, regridding, restart or cosmological
background/ICs. Those remain required next work. The ordinary econs diagnostic
omits native QUMOND field energy and is not used as total-energy evidence.

Updated-source default/frozen audit manifests1276001/1276002 verify. All sixteen
old/new-default-off gravity arrays are bitwise equal. The frozen-source native
publication verifier also passes. No disc survey rerun was needed for this
coupling change; numerical implementation and evolving results are evaluated
within their stated activation, and existing default/frozen behavior remains.

## Conservation check for a changing hierarchy

The evolving composite path currently bypasses the native refinement sweep at the start of the coarse step. The stored Newtonian and QUMOND fields use native cell addresses. Reusing those arrays after grid relocation or reuse of a cell address would attach potentials to the wrong volume. The stage-history check therefore rejects changes to grid membership, positions, and child links.

A synchronized refinement step belongs between completed gravity intervals. The first bounded regrid calculation should perform the gas remap at fixed physical time, rebuild the leaf and face geometry, and solve the two force stages from the remapped source before starting the next gravity interval. A cold field reconstruction at the remap epoch avoids importing the old geometry's potentials as new cell values. Remapping and field reconstruction require their own validation before the physical timestep advances. Later restart and particle support also require reconstructing their mesh-dependent state.

The [remap inventory](tools/rar_amr_remap_inventory.py) reads two small periodic hydro outputs at the identical code time and scale factor. It validates the AMR child links and integrates the stored conserved variables over the common coarsening of both hierarchies. Each comparison region is a leaf of at least one mesh. Covered parent cells do not add to the integrals. The output records each variable's signed global change and the sum and maximum of absolute local changes. The test uses outputs immediately before and after pure gas remapping, with no transport step or source update between them. Hydro variable positions above the standard density, momentum, and energy entries follow the run's recorded build and physics configuration.

```sh
python provenance/tools/rar_amr_remap_inventory.py BEFORE.h5 AFTER.h5 NEW_REMAP_INVENTORY.json
```

A synthetic HDF5 pair refines one region and coarsens another at the same time. All conserved variables close exactly per region. A second fixture moves mass between two regions while preserving the global mass and the inventory detects both local changes. An offset code time is rejected even when the scale factor is unchanged. The synthetic pair verifies the inventory and supplies no measurement of native QUMOND regridding.

### Native endpoint regrid implementation

The optional RAR_QUMOND_COMPOSITE_REGRID setting enables native marking and refinement after qumond_evolution_end. All levels have completed gas transport, the second gravity kick, and gas restriction before marking. The endpoint marks from fine to coarse and refines from coarse to fine. A sweep with no new or destroyed grids retains the synchronized field cache. A changed mesh discards the old cell-indexed Newtonian and QUMOND histories and saved fields, rebuilds the native leaf geometry, and publishes cold solutions at the unchanged physical time. The code records the grid counts, the gas inventory residuals, and the post-regrid field and face tables when composite export is enabled. The endpoint applies no extra gravity kick. The next coarse interval uses the synchronized field on the new topology.

The first implementation admits the existing serial periodic common-step gas branch with preallocated grid capacity. The mode requires dynamic refinement criteria and excludes the fixed GRAFIC map, particle and sink sources, and runtime grid-capacity growth. The existing initialization, cosmological and thermal restrictions remain active. The flag is off by default. The Intel compiler produced objects for the modified Poisson, composite runtime and AMR-step units against the archived dependencies from Grammar job 1607453. The standalone synthetic remap check still passes. A linked native run that actually creates and destroys grids at completed endpoints remains required to verify field reconstruction and local hydro conservation.

The first [adaptive regression input](../tests/qumond_regrid_step.nml) advects a periodic density wave over 24 common steps on levels 3 and 4. The mass threshold at the coarser level corresponds to unit code density. The wave crosses the threshold as it moves, allowing the native criterion to mark and unmark cells. The adiabatic QUMOND test uses an imposed transverse external acceleration of \(0.5a_0\). The [Grammar runner](tools/qumond_cosmo_step.sbatch) accepts the full revision and the option --regrid. The request is one CPU, 8 GiB and at most one hour for the isolated build and run. No full snapshots or backups are requested. The run retains diagnostic field and kick tables and requires 2 GiB free for the build and records.

The [regression verifier](../tests/check_qumond_regrid_step.py) requires completed timesteps, at least one created and one destroyed grid, and leaf counts consistent with each transaction. Each changed mesh must publish new fields at the same time as the completed step. The following interval must use those fields for the first half-kick and retain the new geometry through the second half-kick. The verifier checks linear solve residuals, the shared phantom flux balance, and the global remap inventory. With composite export enabled, each changed mesh now writes two compact gas tables at the remap epoch. The tables contain integer leaf coordinates and the conserved hydro variables before and after remapping. The verifier uses their common coarsening to measure local conservation and checks the gas mass against the two adjacent gravity publications. The error threshold is (10^{-12}) of the initial integrated absolute magnitude for each field, with the absolute differences summed over the common regions. The sum detects compensating changes between regions. The tables take at most about 100 MB for two 4,096-leaf tables per event over 24 steps. The run still requests no full outputs and retains the 2 GiB storage reservation for the build and diagnostics.

The receipt replay passed with both kinds of topology change. The verifier rejected a stale first half-kick after refinement and a synthetic transfer of energy between two volumes with exactly conserved global energy. The modified Fortran files compiled against the archived CPU modules. The linked adaptive run awaits submission.

### Acceleration across a synchronized mesh change

The adaptive verifier matches each published gravity source to the
corresponding gas density by physical cell address before and after
a mesh change. A global mass comparison alone can miss a local exchange.
For each common volume the verifier averages the acceleration vectors
over the constituent leaves before taking the norm of the difference.
The summary reports absolute RMS and maximum changes in code units
and the RMS change divided by the pre-change RMS where nonzero.
Separate rows distinguish refinement, coarsening and unchanged leaves.

The change includes both the new discretization and the representation
of gas within a common volume. A common-volume average can cancel
opposite fine-scale changes. The statistic measures a jump at fixed
time, not the error against a continuum solution. The current
noncosmological test does not establish convergence during expansion.

For this two-level wave test, the verifier also counts the physical
parent volumes refined and coarsened separately and checks each count
against the native grid transactions. Every exported field must have
positive volume-weighted RMS acceleration matching the solver log to
relative tolerance 1e-12. This requirement is specific to this perturbed
wave. A homogeneous periodic box could have zero acceleration.

The fine_partition_rms_change_code statistic holds each coarse vector
constant over its children and averages squared differences on the finer
partition. It therefore includes subcell structure. Equal and opposite
unit changes across siblings give RMS 1 here and 0 after vector averaging.
Neither measure alone establishes an error bound on the force.

### Proper time before enabling cosmological stellar sources

The [birth routine](../patch/lagRamses/star_formation.kjhan.f90) stores
both t and texp. The [stellar return routine](../patch/lagRamses/stellar_ramses_runtime.f90)
uses texp minus the proper birth epoch tpp. In the expanding box the
hydro step advances t in supercomoving units. Its increment is the
integral of da/(a³ E(a)), where E = H/H0. The proper interval in Hubble
units integrates da/(a E(a)). Substituting the hydro step directly
would substantially overestimate stellar ages at high redshift.

With channel-resolved support compiled and gravity kick logging enabled,
the composite step records texp at both ends and calls the existing SSP
interval conversion with the final time unit and scale factor. The
[paired check](../tests/check_qumond_cosmo_step.py) requires a continuous
proper clock and independently integrates each interval using the GRAFIC
background. It uses the code's 3.08e24 cm per Mpc and 365.25 days per year.
The 2 per cent allowance for table interpolation matches the earlier
supercomoving diagnostic. A separate 1e-8 relative check compares total
elapsed proper time between the two force laws and two step sizes.
Neither tolerance calibrates a stellar yield model.

The [analytic fixture](../tests/test_qumond_proper_clock.py) uses a flat
matter-only universe and rejects a self-consistent substitution of the
supercomoving clock. The new record is required for the paired runner.
Older archived runs lack this record. The cosmological particle guard
remains in place. Checking this conversion cannot demonstrate stellar
formation, SSP mass return, AGN coupling or particle evolution in a
cosmological QUMOND run. Newtonian baryons provide the integration control.

### Cosmological particle storage before star formation

Astra reviewed the separation of storage allocation from particle creation.
The GRAFIC reader normally creates CDM records even when the nominal CDM
fraction vanishes. A binary32 header and a double precision namelist can
also leave a small nonzero mass fraction. With RAR_QUMOND_EMPTY_PIC=1,
init_time checks the serial, fixed-hierarchy gas configuration and each
ic_deltab header before init_part skips the CDM reader. Both header
densities must equal the positive namelist baryon density rounded to
binary32. Legacy headers fail. The normal particle allocation and tree
setup remain active. The existing source and cache checks now reject
nonzero live counts or populated active grid lists in this mode. Species
defaults in unused slots do not represent physical particles.

The Grammar runner qumond_cosmo_step.sbatch accepts a full revision
followed by --empty-pic. It pairs each of the two gravity laws with its
own gas control at z=49, with original cooling and two steps of 0.02.
The controls have PIC disabled. The trials allocate 4096 slots. Compare
the exported leaf tables including both potentials, phantom density and
force, face geometry, and kick tables byte for byte. Require equal clock,
mass and thermal diagnostics and empty particle exports at all epochs.
No snapshots or backups are scheduled.

The standalone test test_qumond_empty_pic.py compiles only the guards
against synthetic state and exercises fabricated records. Integrated
compilation and the four solver runs still require a Grammar job.
Stellar birth, enrichment, sink evolution and AGN feedback remain
disabled. Future stellar runs must account for transfers between gas
and live species before relaxing the empty-list check.

### Cosmological stellar endpoint on the fixed hierarchy

Astra reviewed the extension from empty storage to live stars. The
separate RAR_QUMOND_STELLAR_PIC=1 switch requires the composite history,
publication and evolution flags and RAR_QUMOND_STELLAR_SOURCES=1.
Leave RAR_QUMOND_EMPTY_PIC unset. Both PIC modes start with the same
empty GRAFIC particle allocation and per-level baryon header checks.
Only the stellar mode admits subsequent births. It requires the selected
channel-resolved source model, positive m_star, n_star and eps_star,
metals, original cooling and f_w=0. Birth-property file output is off.
Dust, radiation transport, radioactive decay, sinks and AGN stay off.
The decay routine passes dtnew to the proper-time converter and needs
a separate cosmological treatment. The archived gas-only runner clears
the new switch.

The existing cosmological time integration advances in supercomoving
time t. Birth stores t in tp and proper time texp in tpp. The endpoint
checks proper time even when kick export is disabled. Negative epochs
are valid. The old stars complete their second kick before thermal
feedback. Reconciliation requires each surviving star's committed age
to equal texp minus tpp within the existing deferred interval of 1e-10
in proper code units. The newborn check already requires zero age
progress and the current proper birth time. After gas cooling and birth,
the solver republishes gas and live stellar mass at that same time.
The refreshed field supplies the next interval. The initial roster
must be empty and the later roster must contain only stars with no DM.

The standalone guard test compiles the actual enrichment configuration
and dust modules with selected Fortran checks and synthetic RAMSES state.
It does not run the full solver. The existing four-step noncosmological
audit uses a single clock starting at zero. For a cosmological audit,
match the birth ledger to the proper endpoint in RAR_QUMOND_SSP_CLOCK_V1
and compare each return age with the difference of proper endpoints.
Keep the gravity drift and kick checks on the supercomoving clock.
Require actual births, later positive mass and metal returns, and
matching gas and particle inventories before claiming coupled feedback.
GRAFIC sets mass_sph from the last populated initial level and initializes
missing metal data at a floor. Check the actual stellar mass quantum,
metal inputs, table support, particle capacity and thermal eligibility
before submitting. No cosmological stellar evolution result is reported here.

### Snapshot-free stellar transaction audit

Run `python3 tests/check_qumond_cosmo_stellar.py CASE --steps N --model qumond`
on the compute node after the serial z=49 test (or use `--model newtonian`
for the baryonic control). Keep the existing field, particle, SSP clock,
birth, commit, cooling and inventory exports. This checker expects the
16 Mpc fixture, 18 gas variables, metal in field 6, the eleven elements
in fields 7 through 17, and one SSP commit per old star per interval.
Use non-virial star formation and timesteps larger than the SSP progress
tolerance. The run must contain a birth followed by positive mass and
metal transfer. A short interval without transfer leaves this test
inconclusive and fails its acceptance criteria.

The checker integrates the Friedmann clocks separately, reconstructs
old-particle kicks and drift, and checks that each newborn first appears
at its donor centre at the proper endpoint. It joins the eleven element
receipts to the parent transaction and the changes in the global gas
inventory. It verifies that each target contains its returning star.
Subtracting an independent cloud deposit from the total source before
and after replacement yields two gas density maps. The difference must
agree cell by cell with the accepted births and returns. This tests the
source exchange, not the accuracy of the Poisson solve or the yield model.

The [synthetic replay](../tests/test_cosmo_stellar.py) uses eight leaves,
one birth and one return. Negative tests change a clock, a mass or an
element receipt, add a foreign particle, redirect the receiver, and
transfer density between cells while preserving the total. No live
cosmological stellar calculation was used in this replay.

### Paired z=49 stellar run preparation

For a clean build and both short integrations in a single Grammar
allocation, use one CPU and override the gas-only memory and time defaults.
REV denotes the full Git revision of the isolated source.

```bash
sbatch --mem=32G --time=02:00:00 provenance/tools/qumond_cosmo_step.sbatch REV --stellar
```

The AMR module has changed since build 1602168. The stellar path builds
the hydro kernel from source. To reuse an audited full executable from
[a compatible build](../tests/bimond/build_rational.sbatch), append
`FULL_BUILD_JOB_ID EXECUTABLE_SHA256` after `--stellar` and use the
8 GiB, one-hour defaults. Both paths record the compiler commands for
the IC reader, hydro, cooling, stellar sources and composite evolution.
They check the linked diagnostic strings and hash the executable with
the shared inputs before each integration. BIMOND remains inactive.

The runner stages the four verified SSP inputs from run 1279399.
The reference manifest is under
`provenance/results/rar_native_stellar_1279381`. The two namelists differ
only in use_mond. They share a 16 Mpc periodic box with no CDM, fixed
levels 3 to 5, a common gas perturbation, and 8192 particle slots.
The 1016-leaf fixture can form at most one aggregated stellar particle
per leaf per step. Four steps leave capacity even if every leaf forms
stars. Both cases use original cooling with a UV background and
channel-resolved effective SSP returns. There are no sinks, RT or dust.

The previous gas test logged a background T/mu of 38.35 K. A GRAFIC
temperature perturbation of 127 gives about 4909 K before evolution,
below the non-virial birth cut of 20000 K. The imposed hydrogen density
threshold is 0.01 per cubic centimetre with no overdensity cut.
The efficiency of 0.3 per free-fall time and particle quantum of 0.1
times the finest initial gas mass are test choices. For exactly
representable fractions the initial mixture uses X = 0.75 and Z = 1/512,
with all metals in oxygen and helium accounting for the balance.
Passive fields 1, 2, 3 and 6 hold Z, H, He and O. The checker compares
these fractions with the full gas inventory before the first return.

The sampling check uses the initial 448, 504 and 64 leaves on levels
3, 4 and 5. It verifies the cell-averaged perturbation and the three
baryon header checks. In box mass units the common birth quantum is
`0.1 * (omega_b_namelist / omega_m_header) / 32**3`. The namelist
retains double precision while GRAFIC stores the header in binary32.
The last populated initial level sets the same quantum for all donors.
One occupied cell produces one particle per step, even when the sampler
accepts several quanta. The summary records both counts and checks the
half-cell gas mass limit. These checks cannot establish the stochastic
birth rate or the timing of the first positive return.

At the timestep cap of 0.02 the prior clock implies roughly 0.47 Myr
over four steps. Stars born at the first endpoint would be about
0.35 Myr old at the last. The experiment targets early winds. It
cannot exercise the 40 Myr minimum Type Ia delay. Read actual ages
and returns from both summaries. A failure to form stars or detect
metal return is inconclusive for feedback. Neither calculation is a
galaxy-formation prediction or the halo comparison.

The runner records both absolute namelist paths under
`runs/qumond_cosmo_stellar_JOBID` before execution. The dummy schedule
uses noutput=1, aout=1.1, tout=1e100 and both periodic intervals at
one billion steps. No dumps or backups are expected. The 2 GiB reserve
includes the isolated build, table copies and diagnostics. The
[staging tests](../tests/test_prepare_cosmo_stellar.py) use dummy table
bytes. The four real donor hashes were verified separately on Grammar.

### Separating gravity from stellar momentum exchange

In the cosmological stellar fixture the gas operator records two
half-kicks before the old stars return mass, the gas cools and new
stars form. The first gas impulse density uses the old gas density
and the old field. The second uses the transported gas density and
the new field. Both fields include stellar gravity. Subtract the
independent stellar cloud deposit from each published density before
checking the gas mass accelerated by the field. Both kinetic energy
changes use the transported receiver density.

The stellar checker reads the existing gravity_kicks tables. Require
one record per leaf per phase. Check the change in momentum density
against rho_source times acceleration times half the dynamical step.
The change in gas energy density must equal the change in kinetic
energy density. Join both phases leaf by leaf, then compare volume
integrals after the second kick with the gas inventory immediately
before stellar return. In the separate gas-only cooling test the
thermal operator can run between kicks. The stellar join applies only
to the stellar endpoint sequence.

Each momentum entry records both integrated gas impulses and works
in code units. The sources entry adds the change in gas momentum
to the change in stellar momentum over the fixed-epoch source update.
Complete the old stellar velocities with the last half-kick before
computing the initial momentum. Include newborns in the final sum.
Require closure in each component within 4e-13 plus 1e-11 times the
sum of absolute initial and final gas inventories and individual
stellar momenta for that component. No cancellation across epochs
is allowed. This check does not constrain cosmological expansion,
net gravitational self-force or AGN injection. The synthetic replay
uses no live galaxy or new simulation output.

### Age and composition of early stellar returns

The [first return excerpt](results/rar_native_stellar_1279381/first_return_excerpt.txt)
from the nonexpanding donor run 1279399 records a scale factor of one.
With the [time unit](results/rar_native_stellar_1279381/effective.nml)
of 3.8707679655184575e15 seconds, an age of 0.002 in code units
corresponds to 0.24531 Myr. The event delivered 4.66544e-7 gas mass
and 9.28578e-10 total metal mass in code units. The budget covers
the first age interval. The event cannot date the onset of ejection.
The [archived audit](results/rar_native_stellar_1279381/result.json)
reports 599 commits at step 1 after 599 births at step 0. The proposed
four-step cosmological test uses the same donor files but a different
gas history. The older event establishes early return in one fixture
only. No return at the cosmological starting composition is guaranteed.

The cosmological checker groups receipts by birth step and return
step in return_history. Join the receipt slot to the pre-return particle
identity at each step and use the original donor composition for that
identity. Sum proper intervals after birth to report age boundaries in
Myr. The youngest positive interval has the smallest upper age among
cohorts with a positive gross metal receipt. A positive number by
itself does not establish resolution above the material budget tolerance.

For each receipt and scalar compare the measured gas increment with
the returned gas mass times the original donor fraction. Sum both the
signed difference and the absolute event differences within a cohort.
An unchanged composition can give a positive gross metal return with
zero excess. Opposite signed excesses can cancel. Slot 6 includes
all metals and overlaps the tracked heavy elements in slots 9 to 17.
The stellar runtime uses birth metallicity but does not supply the
individual donor fractions to the yield model. In particular the initial
oxygen-only mixture need not match the table mixture. The excess is
a comparison with passive recycling, not a nucleosynthetic yield.

### Separating the force law from baryon redistribution

The [paired analysis](../tests/compare_qumond_cosmo_stellar.py) reads the
two stellar runs after their individual audits. At a common epoch let
`B_Q` and `B_N` denote the respective gas plus deposited stellar density
fields. Both are baryon-only sources. The QUMOND solve already supplies
the Newtonian potential for `B_Q`, so no extra dynamical run is needed.

```text
g_Q(B_Q) - g_N(B_N) = [g_Q(B_Q) - g_N(B_Q)] + [g_N(B_Q) - g_N(B_N)]
```

The first term changes the force law at the QUMOND baryon distribution.
The second measures the Newtonian response to the changed mass field.
This choice of intermediate field matters because QUMOND is nonlinear.
The imposed Newtonian external field of 0.5 a0 along positive y enters
the QUMOND face flux. Neither internal acceleration includes a uniform
external kick. The Newtonian control contains no CDM halo.

The [operator reconstruction](tools/paired_composite.py) uses physical
leaf centres to recover periodic neighbours and coarse–fine subfaces.
It checks both Poisson equations, the phantom density and the exported
acceleration. The paired report compares the difference between the
two Newtonian equation residuals to the change in the mean-subtracted
Poisson source. This ratio is undefined for zero source change. A large
ratio cautions against attributing a small field difference to mass
redistribution. It does not bound the force error or AMR truncation error.

`paired_forces.json` records the initial field and both sides of each
stellar update. It stops at the first mismatch in scale factor,
supercomoving time or proper clock. Each acceleration RMS uses leaf
volume weights and cm/s². The squared RMS of the sum includes twice
the signed inner product. Opposing terms can partially cancel. The
source update compares vectors at the same time before taking the RMS.
Gas conversion into extended particle clouds can change this field even
when total baryon mass is conserved. The paired birth record compares
the masses formed in corresponding cells. The sum of absolute cell
differences can remain positive when the two totals agree.

The [periodic wave tests](../tests/test_compare_cosmo_stellar.py) use
an independently integrated one-dimensional flux, shuffled cell IDs,
opposing force terms and an intentionally mismatched clock. The
[refinement test](tools/test_paired_composite.py) also checks a transverse
external field across coarse–fine interfaces. These synthetic examples
do not measure the response of the cosmological stellar runs.

### Instantaneous external field response at fixed baryon density

For each common stellar epoch, keep the QUMOND run's Newtonian potential
and leaf geometry fixed. Recompute the nonlinear face flux without the
imposed field. The divergence of the imposed minus zero-field flux gives
the source for a periodic correction solve on the same AMR mesh.
The operator uses the same transverse correction at coarse-fine faces.
GMRES fixes the constant mode by subtracting the volume mean of the
trial potential from the Laplacian. Check the residual again without
the gauge term and require a relative Euclidean norm below 1e-9.
An exactly zero source gives zero correction and no relative residual.

The negative gradient of the correction gives Q(external) minus Q(0)
at fixed B_Q. Subtract the correction acceleration from the fixed-mass
contrast to obtain Q(0) minus N on B_Q. The fixed_mass_external_split
record gives both volume-weighted RMS accelerations and the signed
inner product. Retain the cross term when reconstructing the squared
fixed-mass contrast. The zero-field reconstruction inherits the residual
of the original solve and the spatial discretization of the AMR mesh.

A periodic wave tests an oblique imposed field. A triangular potential
crossing refinement boundaries tests the sign and amplitude for a
transverse field and the zero-source limit. The postprocessing does
not evolve a zero-field galaxy. The baryons still carry the history
of the imposed field. Job 1747147 predates the stellar diagnostic.

### Evolving the zero-field stellar control

The optional qumond_cosmo_step.sbatch mode --stellar-zero retains
both --stellar cases and adds qumond_zero. All three start from the
same GRAFIC files and use the same SSP tables. Each advances four
steps on the fixed z49 test hierarchy. The two QUMOND namelists
differ only in g_ext_mond. The runner checks the effective vector
before launch and the exported code-unit coefficients at every epoch.
The third case uses the same inaccessible output schedule. No snapshots
or backups are requested. The same full-build resource rules apply.

Write B_e and B_0 for the two evolving QUMOND mass distributions.
At each common epoch the external_history entry in paired_forces.json
uses the vector identity

    Q_e(B_e) - Q_0(B_0) = [Q_e(B_e) - Q_0(B_e)] + [Q_0(B_e) - Q_0(B_0)].

The first term uses the instantaneous solve. The second term retains
the difference between the two mass histories at zero imposed field.
The signed inner product accounts for reinforcement or cancellation.
The second term includes numerical residuals. It does not isolate
stellar feedback from gas transport. Compare the initial value against
the later terms. The initial mass and Newtonian potential must agree
exactly. Stop the comparison at the first unmatched time or clock and
inspect first_unmatched_step before interpreting a final difference.
The auxiliary zero_minus_newtonian_rms_cm_s2 compares the evolved
zero-field case to Newtonian baryons. No case includes CDM or AGN.

### Matched stellar births and partial comparisons

For each matched post-source epoch, map each case's birth ledger onto
the same ordered physical leaves using the local storage IDs for that
case. The external_birth_overlap entry compares formed stellar mass
in the imposed and zero-field runs. The shared mass sums the smaller
mass in each cell. The three-way sum includes Newtonian baryons in
the minimum. The two excess masses include unequal births in common
cells. Their difference gives the signed total change and their sum
gives the absolute cell difference. Equal totals can hide different
birth sites. Stochastic sampling limits interpretation of a single pair.

The command requires the initial state and both sides of all four
updates for a complete comparison. On a later clock mismatch the JSON
retains matched epochs, the first unmatched step and all clocks at
the mismatch. The command exits unsuccessfully after writing the
report. The Slurm wrapper marks FAILED and cannot reach COMPLETE.
A partial comparison does not imply a failed individual evolution.
