# How much does the instantaneous Hubble term change the contraction test?

We held the measured positions, gas densities and peculiar velocities
fixed at a ≃ 0.100031. For each sphere the critical expansion rate is

Hcrit = −Σ m r·u / Σ m |r|².

Here r and u are proper offsets and peculiar velocities about the
gas centre of mass. We selected centres with H below the smaller
of the two critical rates measured at 116 and 232 proper kpc.
Direct sums at each threshold check the FFT calculations.
All rows use the same 16,777,216 comoving centres.

| Gas snapshot | H = 478.17 km/s/Mpc | H = 1198.47 km/s/Mpc |
| --- | ---: | ---: |
| QUMOND | 262,710 | 22,582 |
| ΛCDM | 21,409 | 0 |

The QUMOND background supplies the smaller H and ΛCDM the larger.
The diagonal reproduces the reference runs. Off-diagonal entries
change only the instantaneous Hubble term. The difference in counts
persists at either common H. The relative abundance of contracting
centres at fixed H cannot isolate gravity because the simulations
already differed during their evolution. In particular, the two
off-diagonal counts do not form a comparison at common H.

## Quarantined sensitivity calculation

Job 1893588 stopped because the half-step sample was absent from
the accepted catalogue. Job 1893616 used the separate diagnostic
catalogue from 1893459. The failed run 1797701 is still excluded
from the physical comparison above.

At the native QUMOND H the half-step diagnostic gives 259,183
centres. Of the reference centres 4,470 no longer pass, while
943 more enter the selection. The intersection has 258,240 centres
and the union 263,653. The upper decile in the initial long-wave
density field contains 54.71% of the half-step sample and 54.93%
of the reference sample. These numbers do not certify convergence.
The failed dataset has no role in the accepted two-by-two table.
