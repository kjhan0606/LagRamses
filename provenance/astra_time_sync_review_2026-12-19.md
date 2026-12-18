# Astra review: AMR time integration for the paired zoom

The project objective is a matched LCDM–QUMOND cosmological hydro zoom,
with a realized high-resolution particle census, contamination checks and
force convergence at observed radii. The synchronized flux experiments
1780704/1780809 and forced-face audit 1780700/1780813 test one initial LCDM
coarse step; they do not establish long-term hydro or gravity accuracy.
The QUMOND synchronized ledger test is underway separately as 1780836.

## Decision

Use a common hierarchy timestep for the initial paired comparison while
checking both runs' effective settings and force accuracy. The current
QUMOND composite runtime sets one timestep for occupied levels and checks
that the hierarchy clock advances once before publishing the new field
(`patch/lagRamses/qumond_composite_runtime.f90`, evolution begin/end).
Its asynchronous force update is not established. Do not disable these
guards to enable AMR subcycling. Synchronous execution is a model and
numerical limitation and may increase cost; it is not a validation of the
underlying QUMOND cosmology or a guarantee of convergence.

Astra recommends postponing asynchronous transport until it is required
for feasible production. The matched synchronous path has higher priority
than a separate LCDM-only subcycling benchmark. Continue the already
running QUMOND ledger, parent selection and physically necessary force,
thermal, feedback and resolution checks. Do not treat the forced LLF flux
or the smooth initial step as a naturally triggered positivity test.

## Subcycling risk if pursued later

In `patch/lagRamses/amr_step.jaehyun.f90`, child timesteps can depend on
CFL constraints and the parent interval is updated after child advances.
A limiter that assumes the initial parent interval for a coarse gravity
half-kick must verify it equals the interval ultimately used by the
setter. A first limited LCDM-only experiment could subcycle L14 twice
within L13 and check the actual clock, conserved coarse/fine updates,
owner and ghost exchange, and thermal states. It must detect hierarchy
or ownership changes and must not claim validity for arbitrary unequal
child intervals. The four fine subfaces and both actual substeps need
individual time-integrated flux accounting; no extra averaging factor
should be inserted without deriving it from the update convention.

These observations are a design review, not an implemented subcycling
scheme or a passed production gate. Force-field boundary errors,
cosmological initial conditions and feedback remain separate questions.
