# Paired LCDM particle reader

On Grammar, after the restricted IC job has passed its artifact checks,
build the existing test_grafic_zoom_reader target with the matched CPU
configuration in an isolated checkout. Within the allocated job run

    python -B tests/check_grafic_zoom_particles.py bin/test_grafic_zoom_reader --paired-lcdm "$ic/paired/lcdm"

Use a single process. This invokes the existing sample cases as well as
the full paired particle case. No RAMSES time loop or dump is requested.
The test constructs the prescribed hierarchy in memory. The independent
reader checks the two masks on disk and verifies every reported leaf,
including its ID, particle type, mass, displaced position and velocity.

A 16³ base with 4³ refined cells has 4032 coarse and 512 fine particles.
Their integrated mass in box units must equal 1 minus the baryon fraction
from the extended header. The paired case requires explicit displacement
files on both levels. It excludes external IDs and velocity-derived shifts.
It exercises init_part on a prescribed tree. A full run still has to
verify that AMR constructs this tree from the mask, deposits the correct
density and advances the coupled system.

The Python test_paired_grafic_reader suite supplies synthetic stdout to
test the verifier. Only the compiled reader invocation checks init_part.

## Combined Grammar job

From the project checkout use a full committed revision. The combined
mode includes the spectra analysis and restricted IC stage. Run only
this job when requesting the combined check.

    sbatch --parsable --mem=32G --time=02:00:00 provenance/tools/qumond_parent_spectra.sbatch REV --paired-reader

Allow 4 GiB for a new isolated source checkout, build and logs. The
standalone target calls the initialization routines without entering
the RAMSES main program. There is no run namelist, output clock,
snapshot, backup, force solve or time integration. The default
spectra and --paired-ic modes do not build the reader.

The compiled paired-gas test visits all 4096 coarse cells including the
64 refined parents and 512 fine cells. For each branch the checker
compares coordinates, flags, density and all three momentum components
with the two GRAFIC levels. Only leaf cells supply particles. Require
both COMPLETE and READER_COMPLETE, no FAILED marker, and verified
artifacts.sha256, paired_inputs.sha256 and reader.sha256. Preserve
the separate gas.log and particles.log. No other mode establishes
compiled reader agreement.

## First-step mass and momentum check

After the reader stage the separate paired_step_inventory.patch inserts
two calls to the existing leaf inventory in an isolated source checkout.
Use only for the one-rank adiabatic comparison, with RAR_GLOBAL_INVENTORY=1.
The first call follows base particle tree construction. The second follows
the base particle merge and optional QUMOND update. The three configurations
from paired_step_inventory.settings use the existing qumond_cosmo_step.nml.in
template. Provide the LCDM pair of levels to lcdm and the same baryon-only
levels to newtonian and qumond. The latter pair isolates the force law.
The LCDM branch also changes the background and initial perturbations.

For nstepmax=1 the first coarse pass reaches its endpoint. The next pass
begins before update_time checks the step limit. Require both beginnings
and one endpoint, with no extra clock advance on the last entry. Check
the final run marker separately from successful initialization. Apply
the checker to a completed log with the parent directory containing
ic4 and ic5 and the branch name. Inspect solver convergence, actual
output paths and the output policy separately before accepting a run.

The mass reference uses only leaves. The velocity conversion uses
the stored header scale factor divided by H0 times box length. The
namelist sets omega_b to the exact promoted header value since the
solver reads omega_m from disk but retains the configured omega_b.
Require the initial mass and each signed momentum integral to agree
with the files. Scale the error allowance by the sum of absolute
contributions so nearly cancelling momenta remain testable. Require
the expected CDM mass and particle count at each sample. Later gas
mass differences are reported without classifying convergence. The
diagnostic excludes cooling, star formation, metals and feedback.

## Separate first-step allocation

After inspecting the compiled reader results, the CPU runner accepts a
full committed revision and the verified Grammar job number.

    sbatch --parsable provenance/tools/paired_first_step.sbatch REV READER_JOB

The job requests one core, 32 GiB and two hours. It requires 4 GiB of
initial free space and 256 MiB for small diagnostic files after building.
It runs three fresh one-rank calculations in one allocation. The job
pins the template, checks the parent files and reader build, applies
the inventory patch in a new checkout and records absolute namelist
paths before execution. The unmodified scientific solver sources and
Makefile must match the reader revision. Only the diagnostic patch is
applied in this job. Each case requests one complete adiabatic coarse
step and has no reachable scheduled or periodic dump. Inspect the logs
for timestep, solver iteration counts, temperatures and memory use
before considering any longer run.

The LCDM branch uses a native adaptive timestep and live particles.
Its FFT and refined gravity solve run independently of the gas-only
composite tests. Only the latter share the 0.02 timestep cap, identical
gas fields and background. Verify their actual clock agreement, leaf
coverage, force coefficients, gas kicks and internal energy. The RMS
differences in summary.json use volume weighting in code units. The
LCDM inventory has its own epoch and is excluded from that difference.
No stellar sources, cooling or feedback enter this diagnostic. A pass
does not establish a common final epoch across all three branches or
validate galaxy formation.

### Common initial acceleration sample

The isolated first-step patch writes paired_force_4.tsv and
paired_force_5.tsv during the first native LCDM solve, immediately
after force_fine and before velocity synchronization. Each header
stores a and the acceleration unit in m/s² from units(). Each row
contains the zero-based xyz index, leaf flag, potential, signed
xyz acceleration and deposited density. The reader checks the epoch and unit against the
gas-only initial exports and the solver's 3.08e24 cm per Mpc constant.

Compare the negative fourth-order potential gradient with the native
force on all 4096 periodic base cells and the 64 fine cells with
complete five-point stencils. The 448 boundary cells require coarse
interpolation and have no independent stencil check. The test checks
the gradient of the exported potential only. It cannot validate the
potential or establish AMR convergence.

Match the 4544 leaves by level and physical centre, excluding covered
base cells. Report volume-weighted RMS accelerations and vector gaps
in m/s², RMS ratios and normalized vector inner products. Report
base leaves, fine interior and fine boundary separately. This initial
comparison uses z=49 GR seeds. The QUMOND to LCDM ratio includes
different source fields, background parameters and numerical methods.
The gas-only Newtonian pair isolates the change of force law under
the prescribed common inputs. No galaxy rotation curve is inferred.

### First-step durations and gas velocities

The physical_response section estimates elapsed Myr by integrating
da/(a H) over the two inventory epochs for each background. The estimate
uses 3.085677581491367e19 km per Mpc and Julian years, independently
of the simulation clock. The duration ratio diagnoses unequal steps.
Do not rescale the native LCDM endpoint into a matched gravity response.

For the two gas-only runs, convert velocity to km/s with box H0/a_end.
Subtract Newtonian from QUMOND after dividing each branch's transported
momentum and both impulses by its own final gas density. The first
impulse uses the initial density as source. The pre-kick term can
include gravity in the flux predictor. The three contributions must
recover the endpoint velocity. Each Gram matrix contains mean vector
dot products weighted by leaf volume within the indicated region.
Summing all nine entries gives the squared RMS gap, including signed
cross terms. Direct vector sums avoid cancellation errors in the RMS.

### Native base density and Poisson equation

For the single-rank LCDM case reconstruct the entire periodic base
source from the parent GRAFIC files. Collapse each refined gas oct
to its total mass and first moment before CIC assignment. Deposit
each displaced CDM particle individually using its original leaf
volume and the reader's binary32 displacement conversion. Use the
promoted matter densities from the extended header. Record both
species masses and the covariance contribution to the variance of
the total density. Require the maximum absolute discrepancy in code
density across 4096 base cells to be at most 1e-9.

Apply the seven-point periodic Laplacian in real space to the
exported base potential. Compare with 1.5 Omega_m a (rho - mean rho)
using a relative L2 tolerance of 1e-9. This comparison drops the
constant mode, so retain the separate absolute density check.
The two tolerances are diagnostic choices pending measurement in
the compiled job. Neither test constrains the fine-grid potential
boundary interpolation. The periodic check uses the cosmological
Newtonian source and does not apply to the QUMOND phantom density.

### Gas momentum across refinement levels

The paired.json gas_restriction entry measures a consequence of
averaging density and velocity separately. For each group of eight
children, compare the mean of density times peculiar velocity with
the parent product. The difference includes a density and velocity
covariance and a residual from storing the two levels as float32.
The report divides each contribution by the mean child density before
computing an equal-parent-weight RMS. The internal variance measures
the mass-weighted mean squared vector speed about each group's own
mass-weighted velocity.

Both regions report the signed change from replacing parents by children,
normalized by the cosmic mean gas mass in the entire box. The refined
entry gives the actual change from uniform level 4 to the prescribed
tree. The unrefined entry gives the additional change from the tree to
uniform level 5. No velocity correction is applied. Compare each
branch with its own initialization before interpreting a velocity drift.

### Interior multigrid residual for the initial LCDM field

The native force headers include the solver's global density rho_tot.
Subtracting the mean of the refined tile would erase its net overdensity.
For the central 6³ cells with complete face neighbours and the central
4³ cells with complete force stencils, native_gradient[5].poisson records
the relative L2 and peak absolute errors of the seven-point Laplacian
against 1.5 omega_m a (rho - rho_tot) in code units. Each cube also has
a signed integral check from the outward flux of grad(phi) across its
six faces minus the integrated source. The flux uses the potential
gradient, opposite in sign to the acceleration. No periodic wrapping
is applied to the patch. The base report includes rho_tot minus the
measured periodic mean.

These are measurements without a calibrated fine-level acceptance
threshold. A harmonic error from the coarse boundary can leave the
interior Laplacian unchanged. Neither this check nor the force stencil
establishes AMR boundary accuracy or QUMOND convergence.

### Shared gas source at the initial epoch

The initial_gas_pair report compares the two baryon-only exports through
the first Newtonian potential, including cell IDs, geometry and gas density.
The single-rank initial solves use identical sources and zero initial
guesses. Their exported Newtonian potentials must agree exactly. The
second potential, phantom density and final forces may differ.

Read ic_deltab directly in GRAFIC plane order (z,y,x) and compare the
converted gas density to the source at each physical cell centre with
relative tolerance 2e-12. Check 4032 coarse leaves and 512 fine leaves
separately. A shared axis exchange preserves integrated mass and equality
between the two runs while failing this spatial test. This check does
not constrain subsequent density evolution or the distinct LCDM source.

### Composite gas fields on both sides of the refinement interface

At both epochs the paired runner reconstructs periodic neighbours from
the leaf positions on a 32³ ownership map. It groups adjacent unit tiles
by the cells sharing them, independently of native face numbering.
For zero external field, paired_composite.py reconstructs the least-squares
slopes, transverse corrections at split faces, nonlinear phantom flux,
both Poisson equations and the acceleration from the final potential.
The global volume-weighted relative L2 limits are 1.1e-9 for the two
Poisson residuals (solver target 1e-9 with 10 percent reconstruction
margin) and 1e-11 for phantom density and force. The Newtonian control
requires zero phantom density and omits its undefined relative error.

The 384 mixed subfaces touch 96 coarse and 296 fine cells. Each side
and each remaining interior has a separate report in code units, including
signed phantom mass and absolute RMS residuals. These interface groups
differ from the wider force-stencil boundary used for native LCDM.
An exact periodic triangular potential checks normal and tangential
linear fields across split faces. Its density lies away from the interface.
This tests discrete consistency. Curved-field truncation errors and
continuum convergence require actual resolution comparisons.
