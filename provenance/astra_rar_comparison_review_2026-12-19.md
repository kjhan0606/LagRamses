# Astra review: priorities for the ΛCDM–QUMOND zoom comparison

This review concerns the calibrated initial conditions and short startup
tests, not a formed galaxy or a final RAR measurement. The two models share
phases and primordial amplitude but use different background and transfer
assumptions. The QUMOND baryon-only GR-derived transfer is phenomenological;
equal random seeds do not imply equal initial gas fields.

## Separate the initial velocity contribution

The calibrated z=99 central L14 128³ cube has baryon-only-to-ΛCDM velocity
increment RMS ratios 0.002462, 0.002823 and 0.003687 at one, four and sixteen
cell separations, respectively (1782221). These differences already exist
before either force solver acts. The same-field Newtonian-baryon/QUMOND
diagnostic measures a change of gravity for fixed inputs; it is neither a
ΛCDM control nor a removal of initial transfer differences.

An informative follow-up is a short 2×2 baryon-only control: use QUMOND and
Newtonian gravity with each of the two velocity fields while holding the gas
density, thermal state, tracer selection and time integration fixed. The
velocity-only exchange must document units, mean-momentum treatment and the
AMR leaf selection. A difference of differences can then measure how the
gravity response depends on the chosen velocity input. It does not replace a
physically derived relativistic MOND transfer function or a ΛCDM simulation.
The older 1779185 cross-input experiment exchanged density as well as velocity
and does not answer this narrower question.

Do not treat the MUSIC `refmap` as the live AMR leaf set: it encodes
refinement requests, while the simulation also creates buffer grids. For
momentum matching, obtain the owner-only cells with `son==0` from the actual
initialized hierarchy and verify their global volume, parent/child uniqueness
and keys. Alternatively, run identical reader-only initializations before any
evolution and compare the leaf inventories directly. Apply one physical bulk
offset to the exchanged velocity field, converting it to each level's GRAFIC
payload using the same `dfact`, `vfact` and cell-width factors as
`init_flow_fine.f90`. Do not subtract unrelated per-level means. Re-read the
float32 files and check residual mass-weighted momentum and boundary
continuity before any evolution. This artificial velocity exchange is a
controlled baryon-only sensitivity test, not a cosmological growing mode.

The current `astra_velocity_swap.py` preparation uses the leaf flags in
`peak_dual_series_1776625/output_00001` as a proxy. Its information file
identifies coarse step 8 and `aexp=0.0100759619229271`, not the z=99 initial
state. Matching aggregate leaf counts and masses does not by itself prove
that this pilot topology equals the calibrated initial topology. The saved
leaf-key hashes must be compared with the actual calibrated initialization
before any regrid, or with a later calibrated snapshot only if the complete
intervening history proves no regrid and the snapshot keys match. Until that
check, regard the prepared bulk correction as provisional rather than an
established initial momentum match. The pilot's instrumented log contains
no regrid event through that output, which supports unchanged pilot topology;
it does not establish equality with the calibrated initial topology. For the
current headers and initialization, the per-level physical-to-code velocity
conversion is common across the included levels. The stored velocity residual
of at most 3.40e-7 km/s in job 1782422 therefore applies to the proxy leaves.

Subsequent Grammar reader job 1782424 independently initialized the original
and swapped inputs with the QUMOND executable before the first force solve.
Its signed owner-cell keys agree for the two inputs, reproduce the pilot leaf
hashes, and cover the verified parent/child hierarchy. The mass-weighted bulk
velocity difference is at most 3.40e-7 km/s; the total mass, tracer moments
and reconstructed thermal energy agree at the precision recorded in
`analysis/astra_velocity_reader_1782424/summary.json`. This closes the
initial-leaf proxy question for that QUMOND initialization. The check does
not compare every initialized velocity with its source file independently,
and it does not independently probe the Newtonian initialization. Nor does
it validate the adopted velocity field as a MOND cosmological growing mode.

Astra's subsequent review of revision `e0a8c669` found no clear launch-blocking
error. Grammar jobs 1782431 (QUMOND) and 1782432 (Newtonian baryons) wait for
their prerequisite checks; they must not be submitted a second time. Their
planned step-8 output does not establish that the mesh was unchanged at every
intermediate step, and the first-publication check compares aggregate force
statistics rather than every force-vector component. The face test bounds the
change introduced by bulk correction; it does not establish the physical
validity of the donor velocity field. The planned four-way interaction
measurement is an initial-velocity sensitivity control, not a ΛCDM–QUMOND
galaxy comparison. Interpret it only after the individual runs and matched
positions, times, masks and regridding histories have been checked.

## Compare birth decisions at the same resolved state

The 19-field QUMOND startup 1781562 completed its single-step common-mask
check. Its success establishes that one input selection was read and advanced;
it does not establish that corresponding gas elements will form the same
stars or black holes. The planned ΛCDM and QUMOND runs allow different finest
levels (L15 and L14), and their tracer implementations differ.

At a matched state, conservatively restrict the L15 quantities to L14 and
evaluate both actual birth decisions on the same cells. Report changes in
eligible gas mass and decisions due to density thresholds, Jeans criteria and
sink exclusion radii separately. A geometric mask overlap alone is not this
physical comparison. Retain the required mass, metal and energy accounting.

## Test feedback ordering and the black-hole population

The fresh-sink QUMOND path used by 1781562 has a documented one-newborn
restriction; its feedback, creation and cooling order differs from the ΛCDM
path. A multi-seed physical population requires the separate guarded
implementation and restart/merger tests already described in
`astra_peak_dual_reference_1781562.md`. In addition, on an identical
synchronized state compare the relevant old/new sink roster and feedback
order using one step and two half steps. Track mass, metals and all feedback
energy reservoirs, including whether a newborn receives a retroactive or
duplicate update. Do not interpret AGN population differences before those
checks pass.

These are suggested diagnostics, not completed calculations. The narrow
velocity-swap and birth-decision controls need no observational selection or
retrospective fit. The one-million-particle target remains a goal for the
formed galaxy, accompanied by explicit radial force-resolution convergence;
the initial marked Lagrangian count does not by itself establish it.
