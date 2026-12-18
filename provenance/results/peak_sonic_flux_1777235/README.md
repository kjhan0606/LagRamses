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
