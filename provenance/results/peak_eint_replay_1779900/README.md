# Effect of gravity in the MUSCL predictor on early gas transport

Grammar 1779900 used revision cc7ebffc and [build 1779894](../peak_predictor_1779894/).
The effective namelist matches [the control](../peak_eint_audit_1779825/).
The eight ranks all called the wrapper and matched the printed initial
stage summaries. Both updates covered 16,777,216 leaf cells each.

| Negative states before the explicit kick | First step | Second step |
|---|---:|---:|
| Control with minmod slopes | 73,232 | 534,095 |
| [Zero slopes](../peak_eint_audit_1779852/) | 9,433 | 105,198 |
| Minmod slopes and zero predictor acceleration | 0 | 0 |

With the wrapper, all five stages on both steps had positive minimum
internal energy. The minima after the flux update and reverse exchange
were 1.40253e-13 and 6.49385e-14 in code units. The first update tests
the intervention from a common initial state. By the second update
the states have evolved differently.

This implicates the use of predicted velocities in flux transport at
the tested timestep. It does not identify a unique faulty term or
establish convergence. Disabling this term changes time centering.
Before any production change, check the consistency of momentum and
energy fluxes with gravitational work in a uniformly accelerating flow,
including time refinement and the zero-force limit.
