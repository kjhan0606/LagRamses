# Astra 6.3 advice on cold-gas transport and gravity work

This is a read-only design consultation for the RAR cosmological zooms.
It is not a production validation or a Fable plan-audit verdict. The
review considered the two-step LCDM work test 1779995 and the force-free
cold expansion test 1780178. The 28-step work test 1780046 and the BIMOND
perturbation tests were still running when the review was requested.

## Recommended order

1. Inspect the committed and synchronized internal energies, before
   cooling or any floor, throughout 1780046. Compare the measured global
   mass, momentum and energy changes with the applied sources. The
   flux-only accumulator is an intermediate before the matching source
   term and must not be passed to an equation of state or cooling as if
   it were a completed state.
2. If the fixed-grid evolution passes, apply the same gravity-work idea
   to a short, matched Lambda CDM and QUMOND AMR calculation with the
   production subcycling and MPI exchanges. Check force convergence,
   thermal positivity and the source budget. If it fails, prioritize a
   conservative face-flux limiter on the captured failing state. These
   checks do not establish final galaxy or RAR convergence.

## Gravity and hydrodynamics

In `patch/cuRamses/umuscl.kjhan.f90`, `ctoprim` predicts the velocity
with the old gravitational acceleration for half a time step. In
`patch/cuRamses/godunov_fine.kjhan.f90`, the legacy first kick uses the
old density for momentum but evaluates its kinetic work using the
post-transport state. For ordinary CPU gas, the reviewed candidate
preserves the existing momentum impulse and evaluates the work from the
pre-transport state. With h = g_old dt/2, add rho_old h to momentum and
h dot (p_old + rho_old h/2) to energy. Keep the existing predictor and
last synchronization, and apply each impulse only once. The isolated
1779995 binary tests this update on a fixed mesh only. AMR, GPU, QUMOND,
feedback and long-time energy budgets are not validated by that test.

A temporary pre-kicked transport state with the original first source
and predictor removed is an alternative splitting. Its equivalence must
be checked separately in the presence of floors and other source terms.
Neither removing the predictor alone nor adding an energy floor is an
established production correction.

## Positive states and conserved face fluxes

For a remaining transport failure, compare the high-order flux with a
positive low-order LLF or HLLE update constructed from the same
appropriately time-centred state. Verify the full low-order update is
admissible under an appropriate multidimensional CFL. Blend all
conserved components with one coefficient per face. A conservative
bound can allocate the low-order cell state among the incident face
corrections using positive weights that sum to one, require each
weighted candidate to be admissible, and take the shared bound from both
cells. Simply taking the minimum of independently computed whole-cell
coefficients can remove cancellations between faces and is not a proof
of positivity.

MPI neighbours must use one identical flux and limiter coefficient at a
shared face. At a coarse/fine interface, the limited fine-face fluxes,
substeps and the coarse update need a common conservation and positivity
budget. A coarse-only repair after `make_virtual_reverse_dp` would break
the shared-flux accounting. A synchronized composite-mesh implementation
or a demonstrated allocation across coarse faces, fine subfaces and
substeps is needed before enabling the method with AMR. If the low-order
update fails, reject and retry the affected interval at a smaller time
step or stop; do not silently floor the state.

## Interpretation of the cold-expansion example

The force-free example begins with positive discrete conserved states
and is a useful numerical counterexample. Its initial energies are
point samples, however. The exact cell-averaged energy for a linear
velocity field contains an unresolved kinetic contribution
rho (du/dx)^2 dx^2/24. The thermal energy inferred from a cell-average
state must not be compared directly with a continuum point value as if
both described the same average, and the contribution must not simply
be inserted as heat. Compare properly averaged conserved quantities at
a common final time.

These recommendations do not establish a self-consistent relativistic
MOND cosmology, matching galaxy identity, 10^6 high-resolution particles
per galaxy, or convergence of the force at the observed radii.

## Follow-up from 1780046

The 28-step fixed-grid run reached the target epoch but failed the
pre-cooling positivity check. The synchronized states contained 31,238
negative cell updates, first appearing on zero-based step 9. The
matched original trajectory had 1,705,063 such updates. These are
cell-step counts, not counts of unique cells. The separate
[1780148 audit](results/peak_work_audit_1780148/README.md) found that
cooling restored positive minima, so post-cooling checks would hide the
failure. Do not use the resulting snapshot as an admitted comparison.

The [first failing cell](results/peak_stencil_audit_1780207/README.md)
was traced to its directional transport increments. Alternative shorter
single updates and zero slopes were positive for that one input state;
this does not prove a full trajectory. The [shared-face example](results/peak_face_test_1780198/README.md) tests conservative balance and
positivity only in a standalone cold expansion. The next candidate must
be exercised on the captured cosmological state and then through the
coupled trajectory before AMR or QUMOND use.

## Review of the isolated fixed-grid implementation

Astra 6.3 subsequently reviewed `peak_limited.inc`, the isolated build,
the face kernel and the relevant Godunov call. For an isotropic fixed
grid, the six-face convex decomposition is consistent with the
left-minus-right finite-volume update when the face candidates use the
same old state and half kick. The review found no algebraic defect that
by itself requires abandoning the fixed-grid experiment.

The wrapper computes each copy of a grid or MPI boundary face separately.
A zero aggregate signed flux checksum is necessary but does not prove
pairwise equality, since mismatches can cancel. Validate copies by a
shared global face ID or use an owner-and-exchange scheme before claiming
MPI face equality. The saved wrapper arrays and counters are shared, so
the trial requires one OpenMP thread, disabled GPU hydro and the stated
fixed periodic mesh and gas configuration. Check rank participation,
face and grid counts, the local CFL, committed pre-cooling density,
internal energy and passive densities, plus the full source budget.
Nonnegative passive densities alone do not prove valid composition
fractions or sums. A passing positivity check also does not establish
thermal accuracy, since halving the high-order flux weight is diffusive.
The wrapper does not establish AMR compatibility.

## Review of the 2:1 adaptive interface candidate

Astra 6.3 reviewed the isolated interface test 1780560, the shadow
probe and the Godunov accumulation path. If a coarse step has duration
T and a fine step has duration t, the existing fine-flux normalization
and division by eight give the coarse contribution a weight t/(4T)
per subface. The signs and geometric weights in the isolated example
are consistent with the existing 2:1 discretization.

The directional positivity argument additionally requires admissible
receiving states, a common face flux, a valid wave-speed bound and the
same coarse reference state and physical flux throughout the coarse
step. The fine state can change between fine steps. The four subfaces
and all fine substeps must cover the coarse interval, and all remaining
faces need compatible positivity budgets. Nonnegative passive densities
alone do not establish correct species sums or fraction limits.

The current shadow probe computes a candidate but does not insert the
limited flux into the evolution. It is restricted to the first coarse
step with synchronized coarse and fine time steps. The offline balance
in 1780560 reuses the same arrays on both sides and does not test the
actual MPI reverse exchange or production accumulation. Those results
therefore do not validate adaptive evolution or subcycling.

The recommended next integrated test is one CPU MPI coarse step on the
actual zoom initial conditions. Apply one shared limited face flux to
both receiving cells, verify coarse and fine source states and their
ownership, and compare the actual 18-component updates after reverse
exchange against an independent face ledger. Check raw density, internal
energy and passive minima before cooling and floors, record whether the
limiter actually activated, and include the physical subcycling pattern
before treating the scheme as zoom-ready. The force solver, thermal
accuracy and longer-term QUMOND evolution still need separate checks.
