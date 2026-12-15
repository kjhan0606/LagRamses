# Paired sensitivity of the fourfold DDO 133 signal

Grammar job 1754012 used [revision 0a6f98c](https://github.com/kjhan0606/LagRamses/tree/0a6f98c293f642e100271ade0456b3c1be0d6936).
The [parent calculation](../ddo133_fourfold_1753991/README.md) supplies
six rows per configuration. We match the source, halo family and
offsets, pattern speed and drag before applying a common weak-response
cut across all six rows. The 32 kpc box uses 125 and 62.5 pc cells.
The 64 kpc box uses 125 pc cells. Each mesh uses robust and natural
synthetic beams. We require complete coverage of both beams on all
three meshes for each comparison.

The [minima](products/minima.csv) give the lowest tolerable error
standard deviation in km/s per measured harmonic coefficient among
the six tests for a fixed configuration. The [counts](products/summary.csv)
use a threshold of at least 1 km/s for 90 per cent recovery.
The joint column assumes a predicted fifth harmonic. The free5
column removes the intrinsic fifth harmonic as a nuisance. The
source count collapses all nine halo offsets within each pattern
and drag choice for the free5 criterion.

Only the pattern speed of 10 km/s/kpc with drag 0.5 yields any
configuration above threshold across the six tests. For each halo
family 315 settings pass the weak-response cut at this speed and drag.
The joint prediction clears the threshold for 42 NFW and 43 DC14
settings. With the fifth harmonic free the counts fall to 33 and
21. The surviving NFW choices use tasks 1 and 5, and the surviving
DC14 choices use task 5 alone. Both use the P3 centre and position
angle 20 degrees, with stellar M/L of 0.5 and 0.3 respectively.

The other weak configurations with a free fifth harmonic all require
errors below 0.52 km/s. At pattern speeds of 0 and 10 km/s/kpc,
drag 0.2 leaves no weak cases. Missing weak cases do not provide
evidence against the corresponding flow. The large separation depends
on a restricted geometry and unmeasured response parameters. No
measured velocities enter. A non-spherical halo and gas pressure
remain untested for the combined forcing.
