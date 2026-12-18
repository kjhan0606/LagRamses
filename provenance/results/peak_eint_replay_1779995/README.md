# Propagating time-centred work through two LCDM updates

Grammar 1779995 ran build 1779989 (909144cd) with runner 8319b544.
The diagnostic binary substitutes the first gravity kick in a private
copy of set_uold. The impulse is rho_old h and the work is
h · (p_old + rho_old h/2), with h = g dt/2. The MUSCL predictor and
last synchronization stay active. No production solver was changed.

Each step covers 16,777,216 cells. Stage 1 contains the flux increments
but no matching gravitational work yet. Stage 3 is the committed state.
Stage 4 is the synchronized state before cooling.

| Negative counts | Step 0 | Step 1 |
|---|---:|---:|
| Original synchronized state (1779825) | 73,232 | 534,095 |
| Private work estimate on original trajectory (1779954) | 0 | 157 |
| Flux-only intermediate on new trajectory | 73,232 | 95,343 |
| Committed, synchronized and cooled states on new trajectory | 0 | 0 |

The first three printed stage records of step 0 match 1779954 on all
eight ranks. Each committed minimum matches the corresponding private
estimate within the test tolerance. The minima before cooling are
1.28651e-13 and 3.91514e-14 in code units. The 157 negative cases in
1779954 were estimated on a different second-step input state.

Across transport and the first kick the maximum absolute global residuals
in code units are 2.00e-15 in mass, 9.80e-20 in any momentum component
and 6.26e-24 in gas energy after subtracting the prescribed sources.
These are bookkeeping checks over that interval. They do not measure
total cosmological energy conservation or establish long-term stability,
time convergence, AMR accuracy or a corrected QUMOND solution.
