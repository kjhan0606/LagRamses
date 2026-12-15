# DDO 133 centre choice at finite precision

Grammar 1755646 used 64848a5. We repeated the [finite tolerance test](../ddo133_bendtol_1755599/README.md)
on 48 mass maps of a single galaxy at 62.5 pc. A single spherical halo
with nonnegative, nonincreasing density must meet the stated peak speed
or log acceleration allowance at all ten rings and the peak bend
allowance across all 20 chords. Each map and allowance can have its
own halo. All 24 Iorio maps admit essentially identical bends (maximum
error below 1e-15 dex) even with the tightest speed or force allowance.

Counts for P3 give feasible / excluded / unresolved maps out of 24.

| Peak allowance | 0.005 dex bend | 0.010 dex bend | 0.020 dex bend |
|---|---|---|---|
| 0.5 km/s | 16/8/0 | 20/3/1 | 23/1/0 |
| 1 km/s | 16/8/0 | 22/2/0 | 24/0/0 |
| 2 km/s | 18/2/4 | 22/0/2 | 24/0/0 |
| 4 km/s | 18/0/6 | 22/0/2 | 24/0/0 |
| 0.02 dex acceleration | 16/8/0 | 22/2/0 | 24/0/0 |

At 1 km/s and 0.005 dex, six excluded P3 maps have stellar M/L 0.3
and two have 0.5. At 0.010 dex only the two robust H I maps with
M/L 0.3 and PA 20 degrees remain excluded. Thus the [exact shape split](../ddo133_bendmaps_1755594/README.md)
does not persist across the mass grid at finite precision.

A feasible map has an explicit halo. The best upper bound uses any
eligible witness from the velocity floor, exact shape search or linear
relaxations. An exclusion requires a dual lower bound above the chosen
bend tolerance. Intermediate cases remain open. The thresholds are
sensitivity choices. No measured velocities, beam model, pressure
correction or observational covariance enter. A flexible halo need
not occur in a cosmological simulation. Independent centre constraints
are needed before assigning physical weight to the P3 differences.

[Counts](products_summary.txt) · [Bounds](products/limits.csv) · [Force ratios](products/witness.csv)
