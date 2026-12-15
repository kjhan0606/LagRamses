# Uniform CPU BIMOND verification

The two-sector checks exercise the `alpha=-1, beta=1` nonrelativistic
equations using tagged ordinary and twin particles. The implementation
currently requires a uniform periodic CPU FFTW grid with CIC assignment.
HDF5 restart requires the same MPI size and ordering. AMR, GPU, and coupled
hydro are not yet admitted.

Build the lagRamses patch with `NDIM=3`, `USE_FFTW=1`, `HDF5=1`,
`USE_CUDA=0`, and `SNRT=0`. Python analysis requires NumPy and h5py.
Use a compute-node allocation for the calculations. The RAR project routes
CPU calculations through Grammar Slurm.

Inside an allocation, create a new run directory and generate inputs:

```sh
mkdir /absolute/new/run
python tests/bimond/verify_bimond_two_sector.py prepare /absolute/new/run \
  --template tests/bimond/source_template.nml
```

The generator creates `equal32`, `pair32`, `pair64`, and `shift32`.
Run the compiled executable with `effective.nml` from each case directory,
using one MPI rank and one OpenMP thread. Each case requests one static
output. Inspect `output_policy.json` and available storage before launching.
The expected four snapshots and ASCII ICs fit within the reserved 1 GiB.

After all runs finish:

```sh
python tests/bimond/verify_bimond_two_sector.py assess /absolute/new/run
```

The verifier independently deposits each particle species and solves both
discrete field equations. Static RAMSES stores interpolated accelerations
in particle velocities, enabling a check of force routing. Identical sector
densities must cancel the differential and phantom sources exactly.

`verify_bimond_evolution.py` assesses four-step `equal16` and `pair16`
outputs. The shared `prepare` function accepts explicit case tuples for
the evolution fixture. Set `static=.false.`, `nstepmax=4`, and
`courant_factor=0.05` in **MOND_PARAMS**. HYDRO_PARAMS is not read when
hydro is disabled. The verifier reconstructs both half-kicks and drift from
saved timesteps, particle identities, and sector fields. A second argument
enables the supplemental `shift64` and `mpi2_pair32` comparisons against
the original static run.

Measured results are retained in
[`provenance/bimond_cpu_2026-11-07`](../../provenance/bimond_cpu_2026-11-07).
The source revisions, cluster jobs, limitations, and remaining acceptance
conditions are recorded in the
[implementation document](../../provenance/bimond_quasistatic_implementation_design_2026-11-06.md).

## Restart check

`verify_restart.py prepare RUN --template tests/bimond/source_template.nml`
generates a four-step displaced-particle run in `RUN/full`. After running
the executable in that directory, `verify_restart.py resume RUN` copies
the second checkpoint into a new `RUN/resume` directory and prepares
three invalid restart cases. Run the continuation in `RUN/resume`, then
use `verify_restart.py assess RUN` to compare final particle states and
both sector fields by identity and physical cell coordinates.

The `wrong_a0` and `missing_identity` cases must report a BIMOND model
identity error. The `wrapped_tag` case must reject particle type 286
before conversion to the one-byte representation. Each invalid case
must stop before writing a new snapshot. The source checkpoints are
copied, never modified in place.

## Signed velocity input

The optional `flow` argument to `plane_wave.sbatch FULL_REVISION` selects
a two-step counterflow. Both sectors begin at cell centres with identical
uniform mass density rho and x velocities ±V sin(2πx) in the unit box.
The first peculiar acceleration vanishes. Let h be the cell width and dt
the first drift interval. For V dt < h the signed CIC density difference
at centre x after that drift is

    −2 rho (V dt/h) sin(2πh) cos(2πx).

The mass leaving a centre is the same for either velocity sign. The
difference of incoming masses depends on the velocities at its two
neighbours. The checker also reconstructs both densities separately,
including their generally nonuniform sum. It checks the common acceleration
against the Newtonian force of the mean plus the phantom force of the
difference. The relative acceleration must equal the Newtonian force
of the difference. Each grid is tested at its force epoch, before the
saved particle drift. The particle check follows each identity through
both kicks and drifts.

The 16³ periodic run needs two HDF5 dumps at fixed a=1. The inoperative
scheduled entry is aout=1.1. Periodic output occurs every step with a
3 MB cap per file. The checker has passed synthetic HDF5 tests. The
compiled counterflow still needs a separate run. This is a local
nonrelativistic test of velocity routing. It does not supply initial
transfers for a cosmological BIMOND model.

## Positive Einstein–Hilbert candidate in a common local background

The separate [static reference](rational_reference.py) uses the rational
interaction in [lagCAMB d098c4f](https://github.com/kjhan0606/lagCAMB/blob/d098c4f/docs/source/bimond.rst).
For the local weak-field action see [Milgrom, equation 12](https://arxiv.org/pdf/1006.3809).
Use G=1, periodic boundary conditions, a uniform cell width and no external
field. Subtract the mean source in each equation. Let S and d denote the sum
and difference of the two potentials. For x = |grad d| the equations are

    Laplacian S = 4 pi (rho + rho_twin)
    div [x/(4 a0 + x) grad d] = 4 pi (rho - rho_twin).

The ordinary and twin potentials are (S+d)/2 and (S-d)/2. Their sum has
Newtonian gravity. The original compiled branch has a Newtonian difference
and a common phantom contribution. Do not use the two solvers interchangeably.

The reference averages eight orientations of one-sided gradients. Each
orientation uses the negative adjoint divergence after evaluating its own
nonlinear flux. The flux magnitude increases with gradient magnitude.
The solver preconditions each residual with the periodic Laplace inverse
and brackets a descent step using the directional derivative. Zero mean
fixes the potential gauge. Equal sources give zero difference without
division by a zero norm. A failed relative L2 residual test raises an
exception. Fourth-order centred derivatives give the reported cell forces.

Astra recommended a continuum source independent of the numerical flux.
The [tests](test_rational_reference.py) use a sum of three unequal cosine
modes for d and differentiate the nonlinear flux analytically. The 16 cubed
relative force error must lie below 0.025 and below 40 percent of the
8 cubed error. The plane test checks the inverse nonlinear flux away from
nodes at three amplitudes. At peak Newtonian field 2 a0 the local
ordinary and twin responses are 3 a0 and minus a0. The test compares
face gradients, separately from the centred force convergence check.

The reference supplies a target for a native gravity implementation.
It does not change the compiled solver, validate cosmological transfers,
resolve the scalar stability problem or establish accuracy on adaptive grids.

### Native positive-EH experimental branch

After Astra review, the opt-in MOND_PARAMS setting
`bimond_rational=.true.` selects the nonlinear difference solver.
Require use_bimond and bimond_twin_matter, mond_mu_type=1, one rank,
a three-dimensional double precision CPU FFTW build, unit box and
uniform levels 2 through 7. The original restrictions on periodic
collisionless CIC runs remain. Rebuild in an isolated directory.
Schema 2 distinguishes rational checkpoints from schema 1. The optional
HDF5 fields omit the shared phantom density for schema 2.

The [kernel](../../patch/lagRamses/bimond_rational.f90) receives two
nonnegative density cubes. It removes the difference mean, fixes both
potential means and requires a relative residual at most 1e-9 within
500 iterations. In amr_step, the wrapper gathers cell centres using
the native blocked indices. It converts a0 to acceleration code units
once and passes the nonlinear difference potential through force_fine.
The ordinary potential then enters the normal gradient calculation.
bimond_finish_fields subtracts the signed difference force from the
ordinary force to recover the twin force. The density scratch array
holds the sum. The ordinary force energy monitor does not measure the
Hamiltonian of the two-sector theory.

The standalone gfortran test uses FFTW under BIMOND_FFTW_PREFIX
(default Python prefix) and bounds checking. It compares the difference
potential and the gradients of both reconstructed sector potentials
against the Python solution on synthetic 8 cubed arrays. The checks
include equal and exchanged sectors and a change in acceleration scale.
These checks exclude the AMR gather, native force interpolation and
particle update. Full executable validation still requires a Grammar
build, first-kick comparison against the same deposited densities,
time evolution and a restart comparison. No cosmological mode or
primordial transfer is enabled.

### Positive-EH checkpoint test on Grammar

Use `build_rational.sbatch FULL_COMMIT` for a clean build. After checking
the build record and obtaining separate simulation approval, use
`rational_restart.sbatch FULL_COMMIT BUILD_JOB_ID`. Only tests/bimond may
differ from the build revision. The runner checks binary hashes, module
versions, actual namelists, free space and solver diagnostics. Each
case uses a fresh directory. Reserve 256 MiB for six new snapshots
(four continuous and two resumed), five copies of the second checkpoint
and logs. Each HDF5 file is capped at 3 MB. The periodic clock writes
each step at fixed a=1. The scheduled a=1.1 and t=1e100 are unreachable.
Backups are disabled for this run by a frequency of 1e9.

The displaced 16 cubed particle lattices have a 0.27 cell offset.
For each uninterrupted step, use the positions before drift for CIC
deposition and force interpolation, then check the resulting velocities
and drifted positions against the same dump. Check ordinary and twin
potentials and accelerations separately and use the sum of particle
momenta for the positive kinetic coefficients. Compare both steps
3 and 4 after restarting at step 2. A transient failure at step 3
invalidates the test even if step 4 matches. Four independent copies
test rejection of schema 1 metadata, missing model identity, changed
a0 and an invalid particle tag. These are controlled mutations of
schema 2 data. A historical executable is not needed to generate them.

### Cross-check against the lagCAMB interaction

From tests/bimond, set BIMOND_LAGCAMB to a lagCAMB checkout at
d098c4fc9b20f9a84a8a5f9d3f095d4b9b4df416 and run
`python -m unittest -v test_rational_fortran`. The optional cross-check
pins the SHA256 of camb/bimond_history.py. Verify the test ran without
a skip. The fixture needs mpmath and sympy as well as gfortran and FFTW.

On eight cells per axis prescribe two Newtonian face gradients in
units of a0 with the same sinusoidal shape, unit peak and opposite
signs half a period apart. Form densities by a discrete divergence
divided by 4 pi G and add uniform offsets to keep both nonnegative.
The offsets drop out of the periodic solve. Plane symmetry and the
half-period sign reversal fix the integration constant to zero, giving
the same local flux inversion as a regular spherical source. Compare
face potential gradients along the sampled axis, with positive sign
for the inward component along the negative axis.

Peak pairs (2,0), (0,2), (3,1), (0.00001,0), (1,100) and (1,1)
exercise sector exchange, mixed sources and equal sectors. The test
checks both potentials against spherical_force_limits and evaluates
the lagCAMB interaction derivative on the Fortran difference gradient
to reconstruct the input flux. Skip the derivative at exact equality
where the higher derivatives are singular. Relative tolerance is
5e-8 with absolute floors of 1e-11 for the gradients and 1e-13 for
the flux, all in units of a0.

Only the static positive-EH kernel is covered. The check supplies no
cosmological initial conditions. The ordinary dust basis response
alone lacks a twin matter current, a physical primordial mode and
a stable scalar history. No archived scalar checkpoint enters the
particle reader.

### Shared spatial volume and false differential forces

The same test also accepts lagCAMB revision
[de381a1](https://github.com/kjhan0606/lagCAMB/blob/de381a1283375d62f53b93f1f861c0c4487bb42c/fortran/tests/bimond_coupled_twin.md).
Only the newer pinned source runs the common_counts fixture. The original
revision remains available for reproducing the static flux test alone.

For equal background coordinate masses, prescribe ordinary and twin
number contrast amplitudes of 7 in the original chart and spatial
volume perturbations of 6 and 1. Multiply all amplitudes by 0.001.
The common transformation subtracts 6 from both counts. The two
normalized grid densities are then identical and nonuniform. The
compiled positive-EH solver must return a varying common potential
and exactly zero difference potential. Depositing the two proper
contrasts (1 and 6) instead gives a spurious source of amplitude
−0.005. The negative control requires a nonconstant difference
potential and sign reversal under sector exchange.

The fixture identifies phases on a unit periodic box. The k in the
synthetic lagCAMB row only enters a velocity transformation with zero
rates. No length, time or acceleration conversion is implied. This
exercise checks input semantics in a manufactured static limit.
It does not establish the relativistic subhorizon matching, temporal
gauge, initial velocity normalization or stability of the scalar modes.

### From a common coordinate current to a particle drift

Use BIMOND_LAGCAMB at de381a1 and run
`python -B -m unittest -v test_current_units` with gfortran and NumPy.
The module current_units.py accepts the two number and velocity rows
from ordinary_volume_chart. It returns linear basis responses only.
No physical mode amplitudes, power spectra or particle files are generated.

Use ordinary dust time tau = Href t and comoving length unit c/Href.
Let L be the physical size of a unit box and T the seconds per code time
at the sampled epoch. With scale factor a, define

    B = L Href / (a c),    x = z/B,    d tau / d t_code = Href T.
    k B = 2 pi m,          displacement = -N / (2 pi m),
    drift = (d z / d tau) Href T / B,
    d N / d t_code = -2 pi m drift.

N is a cosine number contrast. Displacement and drift multiply a sine.
Both sectors use the same B and T. The instantaneous velocity scale L/T
converts drift to a c dz/dtau in the ordinary spatial chart. This is a
coordinate rate with dimensions of speed. An observer's peculiar speed
requires a metric and shift prescription. The twin proper clock does
not replace the common time in the mesh drift. For a comoving box L/a
is constant. The cosmological routine gives T = a²/H0 and the reference
rate Href need not equal H0. A static box uses a=1 and its own fixed units.

The fixture compiles patch/cuRamses/units.f90 with synthetic parameters
and isolates the actual drift statement from move_fine.kjhan.f90. It
checks both signs at a sine maximum with Href=73 and H0=68 in km/s/Mpc
for a=0.25 and 0.5, and checks the static test units. Each check holds
the conversion fixed for an instantaneous kinematic step. On a
centre-loaded lattice a subcell shift s_j in cell widths changes mass
by (s_{j-1}-s_{j+1})/2 plus the second difference of |s_j| divided
by two. For a third harmonic on 16 cells the absolute-value part has
no projection onto the fundamental of the input wave. The deposited
cosine therefore has amplitude sin(6 pi/16)/(6 pi/16) times the
continuum prediction. The test checks both the initial amplitude and
the change during the drift. This factor is specific to the sampling.

The two-sector reader still rejects cosmo=.true. The expanding cases
test unit identities only. They do not exercise gravity kicks, expansion
in a live BIMOND run or the validity of the quasistatic approximation.

### Finite drift across two metrics

Set BIMOND_LAGCAMB to the checkout at a5d7256 for test_interval.py.
CurrentUnits.interval accepts successive samples of the same linear
basis in the lagCAMB coupled diagnostic. Use a comoving unit box with
constant B and T/a² = 1/H0. RAMSES time advances by

    delta t_code = [a²/(Href T)] integral d tau/a².

Use differences of cumulative integrals. The ordinary displacement
comes from the integrated number change divided by −k. The twin
displacement uses initial momentum times the integral of X/b² plus
the driven displacement minus the transformed shift integral. Divide
both by B and by the common code interval to get effective mean
drifts. The endpoint count error is the integrated prediction minus
the endpoint difference. The wrong-clock diagnostic gives the change
in twin count from replacing X/b² by 1/a² at fixed momentum history
and shift. It leaves the ordinary evolution unchanged.

The manufactured history has 1/a² = 4 − tau, X/b² = 1 + tau,
p_t = 1 + tau² and a transformed shift of tau. The test uses the
lagCAMB canonical quadrature and an imposed shift, followed by the
compiled RAMSES units routine and isolated position update. The
amplitudes are derivatives with respect to a formal perturbation
parameter. They are not finite particle initial conditions. This
replay checks the finite conversion and count residual. It does
not provide a live kick, solve the background, or lift the native
restriction on expanding two-sector calculations.

### Twin momentum impulse and drift on the common mesh

CurrentUnits.twin_split replays one interval from the same lagCAMB
samples as CurrentUnits.interval. Write A = X/b², F = integral A d tau,
S = integrated transformed shift, I = cumulative canonical impulse and
D = cumulative integral of A I. With starting momentum p_s and box B,
the effective split in canonical momentum units is

    first  = (D_end − D_start)/F − I_start
    second = I_end − I_start − first
    delta x = [F (p_s + first) − S]/B.

The subtraction of I_start prevents counting earlier kicks twice.
Check the impulse against both endpoint momenta, and check delta x
against the independent interval conversion of the cumulative path.
The returned initial_code_rate uses the interval-averaged metric and
shift. The value is specific to the current interval and cannot be
carried unchanged into the next step.

The compiled fixture extracts the ordinary particle half-kick and drift
statements from move_fine.kjhan.f90 with coupled-DE friction disabled.
Two synthetic particles receive the same starting rate. Their effective
forces correspond to the weighted first kick and half the integrated
impulse, respectively. For the manufactured history above, using half
the impulse over [0,2] overshoots the unit-box displacement coefficient
by 4/3. The two unit intervals each overshoot by 1/6, giving a total
error of 1/3. The weighted replay agrees with the integrated path to
2e-14 in each unit interval. With constant A and linearly changing
momentum, even a nonzero constant shift leaves both splits equivalent.

The comparison uses linear response coefficients. The replay needs
integrated forcing inside the interval. A live solver must approximate
that information from force evaluations. The fixture cannot establish
the accuracy of a live gravity update or stability of either branch.

### Endpoint force test without cumulative impulses

The synthetic step in canonical_step.py takes a half impulse from the
current positions, solves the midpoint displacement with the intermediate
momentum, then evaluates the second force at the new positions. For each
sector use B dx/d tau = A p − S and dp/d tau = f(tau,x). The supplied
shift S can vary in space. The implicit midpoint uses an unwrapped
displacement and samples the shift on the periodic box. Failure of the
fixed point iteration stops the test. The interface assumes a prescribed
shift and momentum-independent forcing. A general geodesic in a perturbed
metric can require additional terms.

Two distinct tests keep the physics assumptions separate.

* A manufactured pair uses A = 4 − tau and 1 + tau, twin shift tau and
  twin force 2 tau. The position error falls by a factor of four on
  halving the step. A periodic crossing checks time reversal.
* In a static box with B = A = 1 and S = 0, two particles of mass 0.01
  move under the positive-EH rational field with a0 = 0.01. At each
  endpoint deposit both CIC densities, call the compiled Fortran
  bimond_rational_grid kernel, take fourth-order potential gradients and
  interpolate by CIC. The 8³ test over 0.05 code time uses 1, 2 and 4
  steps. The ratio of successive position differences was 4.0008 for
  ordinary matter and 3.9995 for twin matter. The corresponding momentum
  ratios were 4.0122 and 4.0007. The four-step endpoint agreed with
  the independent Python field solver within 1e-10 absolute per component.

The ratios assess time integration at fixed mesh for a smooth short
trajectory. The particle loop, deposition and interpolation run in Python.
The kernel test supplies no expanding-background force prescription and
does not enable cosmological two-sector evolution in lagRamses.

### Acceleration rows from the coupled basis

CurrentUnits.mesh_acceleration reads the mesh_acceleration terms from
lagCAMB a5d7256 at the epoch supplied to CurrentUnits. For a constant
comoving box B and dtau/dt_code = Href T proportional to a², multiply
z'' + 2 (a'/a) z' by (Href T)²/B. The test differentiates the converted
drift with respect to code time for a manufactured exponential expansion.
The ordinary shift and the sum of twin lapse, clock and shift terms must
reproduce the supplied totals. These rows are coordinate accelerations
of a linear basis. They cannot serve as extra forces on top of the
static field solver. The lagCAMB current_closure diagnostic tests whether
the two particle counts and velocities suffice at a given time.

### Two-sector acceleration replay

Use coupled.json from lagCAMB 033b5e17d16408a73d818938c9df69a125557ae5
or a compatible diagnostic with scale_factor at all three epochs.
In a Grammar batch job run python -B mesh_replay.py coupled.json and
retain stdout as JSON. Older archives lack the endpoint clocks.
The replay uses one wavelength per box and sets dtau/dt_code = a^2.
The physical box length scales as a. The ordinary factor integral
supplies the code time step even for the twin current because both
coordinate accelerations already use the ordinary volume chart.

The one-step path skips the middle sample. The two-step path retains
the predicted intermediate drift and position and reads the prescribed
acceleration at the middle sample. Errors are signed per sector
(ordinary, twin) and per initial basis column. Offset compares with
integrated currents in box lengths, drift with endpoint rates per code
time and count with the endpoint number perturbation. A cubic fixture
with opposite displacements gives four times smaller position and count
errors in two steps. A perturbed intermediate clock changes the recovered
velocity. Physical basis columns need not follow cubic trajectories.

The acceleration history remains external. No field reconstruction
from particle states, stability selection, IC export or cosmological
particle evolution follows from a small replay error.

### Coupled chart transport in mesh units

The Python diagnostic chart_replay.py accepts coupled.json from lagCAMB
c517b61 or a compatible coupled basis run. The ordered lagCAMB state starts
with ordinary and twin number contrasts followed by both coordinate drifts.
Eight scalar coordinates complete the state. The initial fundamental
matrix in the producer is the identity. Initialize auxiliary rows by name.

For one wavelength per comoving box, D maps counts to displacements by
-1/(2 pi), rates to unit-box drift by a²/B, and leaves the auxiliary
coordinates in lagCAMB units. B = 2 pi/k. The transition from i to j is
D_j T_ji inverse(D_i). The acceleration readout is a_j^4/B times the
lagCAMB force matrix times inverse(D_j). Use the same ordinary clock
for both sectors. Propagate both steps without inserting measured
endpoint rows. Preserve unresolved rank diagnostics.

The output compares signed count, drift and acceleration errors for
every basis column. Scaled row norms use lagCAMB units for comparison
with the high precision calculation. A large difference can indicate
loss of precision or a handoff error. A compared status records
execution only. The diagnostic depends on supplied linear maps at k=10
and does not implement a nonlinear solver or generate initial conditions.

### Compiled linear chart step

The standalone [Fortran routine](../../patch/lagRamses/bimond_chart.f90)
transports one 12-component column at a time in double precision.
The lagCAMB diagnostic supplies the transition and force readout.
The Fortran routine converts the input state to the ordinary chart,
multiplies by the transition, evaluates both forces and converts back.
No measured intermediate state or force enters the second step.
The NumPy path instead transforms both matrices before applying them.

Run compiled_chart.py coupled.json ./chart.so with the shared object
built from bimond_chart.f90. Compare all twelve coordinates and two
forces with NumPy and six endpoint rows with lagCAMB. Scaled norms
divide by the larger of one and the reference row norm after unit
conversion. Report unresolved branches separately. The kernel does
not select physical modes, replace the nonlinear Poisson equation,
add a new particle kick or enable the cosmological BIMOND namelist.

### Finite drift of the rational two-sector source

For each full trajectory step, reconstruct the unwrapped drift from
the prior velocity, both step sizes and the two stored pre-drift forces.
Split each particle path at cell centres where the cell-centred CIC
stencil changes. On each segment, measure displacements in cell units.
The integrated mass crossing the upper face of the left cell equals
mass times signed normal displacement times the mean product of the
two transverse weights. For linear weights a and b the mean product
equals a(mid) b(mid) + delta(a) delta(b) / 12. Sum periodic face
contributions and divide by cell volume. Incoming minus outgoing
flux predicts the density change without using final positions.

Compare against independent CIC deposits before and after the drift.
The trajectory transport entries record peak change and residual for
ordinary mass, twin mass and the signed source difference. Reject a
maximum residual above 1e-10 times the largest density across both
sectors and endpoints. The bound concerns density, so inspect the
reported change before interpreting a tiny difference signal.
The verifier rejects a drift longer than one box along any axis.

The full trajectory uses fixed masses on a uniform periodic mesh.
The test does not change the particle update or the force law.
A synthetic HDF5 first step checks the interface. Only an executable
run can test native snapshots. No expanding background enters here.

### Density response to one rational gravity kick

The trajectory verifier records density_response at each step alongside
the direct transport check. At fixed particle masses, first advance the
previous positions by dt times the previous staggered velocities with
no new kick. Compare the free endpoint with the saved positions by
adding a displacement dt (old_dt + dt) g / 2, using the pre-drift force
of the appropriate sector. The first step uses old_dt = 0. Evaluate
both changes with periodic CIC deposition and independent face fluxes
for each sector and for ordinary minus twin density. Each displacement
must remain within one box per axis, including the diagnostic legs.

At each cell the streaming and kick changes sum to the total density
change. Peak absolute changes need not add. Equal and opposite changes
can hide both terms. The extra segment joins two possible endpoints
at the same time. Its divergence measures the density response to the
kick, while its face fluxes need not reproduce the actual path. The
comparison holds all earlier kicks fixed. No cosmological time or
lagCAMB transfer normalization enters the static-box check.

### Newtonian force sum on the mesh and at both sets of particle sites

The equal-coefficient rational model requires ordinary plus twin
acceleration to equal the Newtonian acceleration sourced by ordinary
plus twin density. At each pre-drift epoch, deposit both masses and
solve the periodic Poisson equation for the sum. Apply the fourth-order
force stencil directly to the Newtonian potential. Compare with the
sum of the two saved accelerations before multiplying by a timestep.
At each ordinary site sample both fields with the same CIC weights.
Repeat at twin sites. Adding accelerations from different sites would
mix spatial gradients into the test.

Each trajectory entry records fields.newtonian_sum for the mesh and
each set of sites. The residual norm must be at most 1e-7 times the
Newtonian signal norm plus a roundoff allowance. Use 128 times double
precision epsilon times the sum of sector norms. At particle sites
allow for further cancellation inside each CIC stencil by interpolating
absolute component values for all three fields and taking the larger
scale. If the allowance exceeds the relative tolerance or the reference
vanishes, report resolved=false and no relative error. An unresolved
entry can still fail the absolute residual check.

This test targets the Newtonian sum assumed in the
[lagCAMB linear comparison](https://github.com/kjhan0606/lagCAMB/blob/a3e7c504d5ad9eb402886d6301ae81473836bce0/fortran/tests/bimond_coupled_twin.md).
The static box has no radiation, expansion or relativistic volume terms.
Agreement cannot establish a common cosmological clock or transfer
normalization. The synthetic snapshot covers the verifier only.
