# Velocity slope sensitivity in the parent gas fields

These are frozen transport increments, evaluated at the registered l_PP
site in a 32 cubed patch at a = 0.020007157295234. Each solve used the
same five conserved fields for that cosmology and two neighbouring cells
on each side. The helper links the native CPU unsplit routine from
1777028 and tests a uniform state and a stationary contact. Gravity kicks,
cooling, stellar sources and expansion are absent from this local trial.
The active scalar fields are set to zero in the probe. The diagnostic
does not advance the saved simulations.

The first QUMOND check (1777216) used a local CFL budget of 0.2. The
three comparison runs cap the step at 0.0425 code units and repeat at
half that interval. The table uses the larger interval. The velocity
column is RMS of the difference between the LLF type 9 and type 1
velocity increments divided by RMS of the type 1 increment. It is not
the change in the gas speed or a rotation curve. Counts give cells
with nonpositive internal energy after adding the flux update.

| Grammar | State | Relative velocity difference | LLF 1 | LLF 9 | HLLC 1 |
|---|---|---:|---:|---:|---:|
| 1777235 | QUMOND | 1.010% | 0 | 0 | 0 |
| 1777236 | Newtonian baryons | 0% | 0 | 0 | 0 |
| 1777237 | LCDM | 33.817% | 36 | 0 | 40 |

The half interval gives 35, 0 and 39 failures for LCDM. No failure in
a frozen update establishes that the original evolution encountered
the same state at its actual time step. The gas states differ between
cosmologies. A differential response could bias a future comparison.
The first evidence needed is a paired check at the finer spatial scale.

## Thermal sign and zero-slope controls

Grammar 1777253 (LCDM) and 1777254 (QUMOND) at 62e7812b reproduced
the first three methods and added LLF without slopes. All initial cells
had positive specific internal energy. All 36 failing LCDM cells in
the larger LLF type 1 step also failed under HLLC type 1. The signs
were unchanged when the conserved-state sum and kinetic subtraction
used extended precision. The Fortran fluxes still use double precision.
This rules out final subtraction roundoff as the sole explanation.

Zero-slope LLF produced no nonpositive cells in either model at either
interval. It changed the velocity increment by 40.58% in LCDM and 3.81%
in QUMOND against LLF type 1. Positivity alone cannot select a solver.
The jobs provide no measurement of a cumulative force or RAR bias.

Grammar 1777242/43, 1777244/45 and 1777246/47 are dependent L14 analyses
of the early QUMOND, early LCDM and later LCDM states respectively.
They use the three-method comparison at 90b3ffdc and require their
source snapshots to pass verification first.
