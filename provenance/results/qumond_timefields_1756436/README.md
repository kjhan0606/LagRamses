# Evolution sensitivity at matched clocks on L8

Grammar 1756436 used 3ea36bc0. Attempt 1756415 failed formatting the
text label for the last row. This reanalysis used existing tables and
verified the source scale factors, time coordinates, gravity constants
and leaf geometry for the three [controls](../qumond_gascontrols_1756355/README.md).
All three histories include the first seven original intervals.
The half-step run contributes every second update through its step 14.
No measurements from a failed update enter this comparison.

The central cube spans [0.5,0.5625) on each axis. Local stellar mass
counts stellar centres inside the cube. Deposited stellar mass weights
each star by its cubical overlap. The gas mass obtained by subtraction
agrees with the incoming gas densities in the next kick ledger.
We verified all acceleration components against that ledger. Changes
in octant or cell accelerations are the norm of the paired vector
differences divided by the norm of the original vectors.

| At original step 7 | Original | Half step | Zero slopes |
|---|---:|---:|---:|
| Star particle count | 63750 | 107952 | 63766 |
| Stellar mass, box units | 0.007361 | 0.007279 | 0.007360 |
| Mass of stars centred in cube | 0.005663 | 0.005565 | 0.005662 |
| Stellar mass deposited in cube | 0.000709 | 0.000697 | 0.000709 |
| Octant field change | 0 | 0.0600% | 0.0968% |
| Cell field change | 0 | 0.0611% | 0.1773% |
| Physical sink displacement from original, kpc | 0 | 15.250 | 0.0000585 |

The half-step change in global stellar mass is -1.103% despite
the large difference in particle counts. The sink offset is already
15.221 proper kpc at step 5. This includes stochastic sampling and
site selection and cannot be interpreted as migration or a pure
integration error. The 40.44 kpc cloud width exceeds the 20.22 kpc
central cube side. Small changes in the pooled field can coexist
with very different stellar sampling and sink positions.

[States](states.csv) · [Paired differences](changes.csv)
