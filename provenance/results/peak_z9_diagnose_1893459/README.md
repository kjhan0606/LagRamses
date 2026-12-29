# Time step sensitivity in a rejected QUMOND run at z ≃ 9

**Diagnostic only.** Grammar job 1893459 reread two outputs of the
100 h⁻¹ Mpc uniform 256³ parent. Job 1795165 passed the original
checks at dt = 0.0425. Job 1797701 failed at dt = 0.02125.
An isolated replay of the original audit reproduced the exception
and its precision report byte for byte. The failed job remains
excluded from the accepted sample. The snapshot completion flag
only records completion of I/O.

## Energy

The 12 differences above both thresholds occurred on MPI rank 11
at steps 2290 to 2418, counting from zero. Nine occurred at local
cell 806025, two at 506641, and one at 499217. Each comparison
picked the same minimum cell before and after the update. All 12
came from stages 2 and 3. None came from the final kick at stages
5 and 6. The extrema of the global budgets passed the wide check.
Those sums cannot exclude a local error.

With h = g dt/2 and old momentum p, stage 2 evaluates
(E + h·p) + ρ |h|²/2. Stage 3 stores E + h·(p + ρh/2).
Here E is the energy after the flux update. These expressions are
algebraically equal. The signed differences in the internal energy
minima were ±2⁻⁷³ or ±2⁻⁷² in code units. This pattern is consistent
with rounding. The log omits the conserved state of the cell and
the local force, so the cause cannot be proven from these data.
The next replay should record those operands and check both paths
against an independent wide evaluation without changing the update
or increasing the tolerances.

## Contraction and peak selection

Both outputs have a ≃ 0.10003091600665. We applied the
[existing selection](../../peak_z9_contraction_2026-12-21.md) and
checked the original 56 centres against catalogue 1797720. Each row
below uses one set of coordinates for **both** measurements. The
counts agree object by object across time steps at fixed coordinates.
The diagnostics are conditional on the rejected run.

| Selection | Centres | Both radii contract | Stable dense core | Three contracting axes at both radii for every fit | RMS change in C at 2 and 4 cells |
| --- | ---: | ---: | ---: | ---: | --- |
| Original | 56 | 44 | 43 | 2 | 0.272, 0.038 |
| Half step | 59 | 47 | 45 | 1 | 0.357, 0.078 |

Only 47 peak coordinates were identical. Different positions can
sample the same structure. The maximum absolute change in C at
the smaller radius reached 1.278 among the 56 original centres.
Agreement of threshold classifications does not imply convergence
of C, the peak catalogue, or the number of galaxies.

[Full diagnostics](diagnostic.json) and [tables](diagnostic.npz)
use q for 1795165 and failed for 1797701. The all_fits criterion
requires a stable core and negative principal rates at both radii
under separate centre shifts, removal of the heaviest cell and
uniform weighting. Ranks start at one in each selected catalogue.
