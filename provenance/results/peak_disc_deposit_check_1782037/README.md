# Replaying the deposited density across a change in mesh

Grammar 1782023 at dd8f9d17 repeated the 128³ particle run from
1781918 and also saved the density of covered cells. Its leaf records
reproduce the archived coordinates, densities and forces at all five
epochs. Two diagnostic runs then used the isolated executable from
1781972. The first supplied the step 2 density at every level, including
covered cells. The second replaced each covered cell by the volume mean
of its eight children, progressing from fine to coarse. The periodic
base solve removes the mean. The two tests prescribe the Poisson source
independently of gas and particle evolution. All three runs have zero
snapshots and backups. The sibling directory peak_disc_deposit_1782023
contains the input files, logs, comparisons and checksums.

Grammar 1782037 at 713120f4 evaluated S = sum(V |g/a|²) over leaves.
The normalization divides out the scale factor in the code Poisson
coefficient. On the final mesh, the first replay has a relative vector
L2 difference of 1.13e-9 from the live run. The following increments
all use the original step 1 value as their denominator.

| Operation | Leaves | S | Change in percentage points |
|---|---:|---:|---:|
| Step 1, live | 1464 | 4.1174992e-5 | 0 |
| Step 2 density on step 1 mesh | 1464 | 4.2057895e-5 | +2.1443 |
| Same density hierarchy on step 2 mesh | 5979 | 4.3017804e-5 | +2.3313 |
| Step 2, live | 5979 | 4.3017804e-5 | less than 1e-7 in magnitude |

The net increase is 4.4756%. The split depends on changing the source
first. That increment includes time evolution, deposition and solver
history. The mesh increment includes the changed quadrature and force
solve. Neither increment measures physical energy loss.

## Why averaging the covered cells needs independent validation

The base source integrates to one within roundoff. The leaf source
integrates to 0.983379 at step 1 and 0.994743 at step 2. Summing child
minus parent contributions recovers the entire difference to 1e-12.
At step 2 the L3 to L4 contribution is −0.001239 and the L4 to L5
contribution is −0.004018. Deposited densities at different resolutions
use different smoothing scales. The leaf integral is a diagnostic of
those sources, separate from the inventory of live gas and particles.

At step 2, substituting child means changes the acceleration vector by
21.59% in volume-weighted relative L2 across the box, 8.12% on L5,
and 2.12% among the 62 finest cell centres in the tilted cylinder.
These are differences between prescriptions. Neither is a truth model.
The production solver remains unchanged. The test uses a synthetic
z near 49 box. It provides no accuracy bound for an evolved disc.
