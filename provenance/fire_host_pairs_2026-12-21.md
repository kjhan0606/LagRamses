# Matched baryonic accelerations in eight FIRE-2 galaxies

Only m11b supplies a matched outer pair. At 9.625 and 11.75 kpc the
Newtonian field of the baryons differs by less than 0.0008 dex on
each of the three selection grids. On the finest grid the Newtonian
field from all matter falls by 0.07596 dex and the QUMOND field of
the same baryons rises by 0.02711 dex. These are changes in radial
acceleration. A decline in acceleration need not imply declining speed.

## Where the radii came from

[Grammar 1798606](results/rar_fire_hostpairs_1798606/census.csv)
recovered the earlier ring selection and applied the [search plan](fire_host_pairs_plan_2026-12-21.md)
to each galaxy. A pair needs at least 2 kpc separation and at most
0.03 dex mismatch on every mesh. Both radii exceed 7 kpc. We checked
coverage, resolution and box size before comparing the two forces.
The closest miss in the other seven hosts was m11d at 10.125 and
12.125 kpc (0.05908 dex). No conclusion about the sign in those
galaxies follows from their lack of matched pairs.

| Spacing (kpc) | Last centre (kpc) | m11b matches | Survive both shifts |
|---:|---:|---:|---:|
| 0.5 | 10.25 | 3 | 1 |
| 0.125 | 10.25 | 28 | 6 |
| 0.5 | 14.75 | 20 | 18 |
| 0.125 | 14.75 | 308 | 232 |

Shifts move both centres by 0.25 kpc inward or outward. The chosen
pair minimizes the worst baryonic mismatch among stable pairs.
The [308 pairs](results/rar_fire_hostpairs_1798606/intrinsic.csv)
share radii and overlapping gas samples in **one** known galaxy.

## Sensitivity to the included mass

[Grammar 1798620](results/rar_fire_hostaperture_1798620/apertures.csv)
tested 14 combinations of grid, domain and source radius. All 308
matches kept opposite signs in every configuration. For example,
on a 640³ grid in a 256 kpc box, increasing the source radius from
20 to 114 kpc changed the Newtonian contrast from −0.07085 to
−0.07374 dex and the QUMOND contrast from +0.02633 to +0.02599 dex.
We changed the mass in the field calculation and kept the original
neutral tracer inside 20 kpc fixed. All eight azimuths at 60° and
both beams gave opposite signs in the [noiseless maps](results/rar_fire_hostaperture_1798620/selected.csv).
The native FIRE gas shows a decline for every view of the selected pair.

## Measuring a sign in a noisy image

![Closest baryonic matches and recovery in mock images](results/rar_fire_pairpower_1798642/power.png)

[Grammar 1798642](results/rar_fire_pairpower_1798642/power.csv)
used 128 noise draws per viewing direction. We re-estimated inclination
and position angle from each image and checked them against the archived
draws. We also recovered the noiseless three-way contrast for each
beam and angle. Each ring must carry at least 1% of the light between
0.5 and 15 kpc, with 20–80% on one side. The five-ring check uses the
original inner footprint. Each entry below averages conditional Gaussian
probabilities over accepted images. We calibrated each 2.5% tail with
the other six directions, excluding the test direction and its opposite,
using a constant acceleration with speed 55 km/s at 9 kpc.

| Beam (kpc) | Peak S/N | Usable / 1024 | QUMOND rise | Total decline | Gas decline | Either sign for constant g |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 30 | 1018 | 3.13% | 7.45% | 9.57% | 5.02% |
| 1 | 100 | 1024 | 6.29% | 36.66% | 53.15% | 5.02% |
| 2 | 30 | 1017 | 2.94% | 7.84% | 8.96% | 5.01% |
| 2 | 100 | 1024 | 5.60% | 38.16% | 48.72% | 5.02% |

At 1 kpc and S/N 100, individual noise draws gave 66 QUMOND rises
and 375 total declines. The false positive counts for constant
acceleration were 25 rises and 32 declines. The [angle table](results/rar_fire_pairpower_1798642/angles.csv)
also reports results with the earlier thresholds held fixed and with
two other velocity normalizations. At 2 kpc and S/N 100 the earlier
thresholds give a combined 5.85% false alarm rate at 55 km/s.

The [original pair](fire_m11b_sign_2026-12-21.md) had higher recovery
at 1 kpc and S/N 100 (12.47% and 91.44%). Choosing a closer baryonic
match does not guarantee better sensitivity. Check expected precision
from the gas image before committing to an independent test. Keep
the velocity data hidden during selection.

These are exploratory calculations on a fixed ΛCDM snapshot.
The two injected fields prescribe circular speeds for the same gas.
Only the native gas carries its simulated velocities. The test cannot
establish the response of a disc evolved in QUMOND, the incidence of
this feature in a population, or its detection in a real galaxy.
