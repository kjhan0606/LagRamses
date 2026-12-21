# Vertical gravity at matched radial acceleration in eight FIRE-2 galaxies

The QUMOND field gives a larger vertical restoring force in seven
of eight galaxies by the median across rings at |z| = 1 kpc. The
comparison uses the angular structure of the simulated dark force
after rescaling it to give the same radial acceleration as QUMOND
at each radius. The median of the eight log ratios is +0.149 dex.
The result depends on the geometry of the halo and the disc.

![Vertical gravity at three heights](results/rar_fire_zsummary_1799616/vertical.png)

[PDF](results/rar_fire_zsummary_1799616/vertical.pdf) ·
[Host statistics](results/rar_fire_zsummary_1799616/hosts.csv) ·
[Orientation test](results/rar_fire_zsummary_1799616/paired.csv) ·
[Sample statistics](results/rar_fire_zsummary_1799616/sample.csv)

Symbols show host medians. Lines span individual eligible radii.
All three series appear in every panel. Asterisks mark the MHD+
galaxies. Other galaxies belong to FIRE-2 Core. Positive values mean
that QUMOND predicts stronger vertical restoring forces.

## What was held fixed?

We used the [specified geometry and cuts](fire_zforce_plan_2026-12-21.md)
at snapshot 600. We compared the two circles above and below the disc
at cylindrical radius R = √(s²−z²) with the midplane circle at s.
A spherical halo with midplane inward acceleration p(s) contributes
exactly p(s) |z|/s to the vertical restoring force at either position.
This follows from the direction of gravity and uses no density profile.
We take p(s) to be the excess of QUMOND over the Newtonian baryon
acceleration. The spherical comparison makes no additional check that
the required profile has positive density at every radius.

For a nonspherical halo we multiplied the actual vertical dark force
by p(s)/d(s), where d is the azimuthal mean of the simulated midplane
dark force. The rescaling cancels its radial amplitude at each s.
It does not construct a self-consistent gravitational potential.
The unscaled native field gives a separate physical comparison using
the dark mass originally simulated. All comparisons include the same
Newtonian stellar and gas forces. The vertical statistic averages over
azimuth and uses the odd part of the acceleration in height.

## Results at 1 kpc

Entries are medians of log₁₀(K_Q/K_model) in dex. The last column
counts eligible rings with at least 100 effective stellar particles on
each side. Each host contributes one median to the sample result.

| Galaxy | Matched FIRE-2 | Matched sphere | Native | Stellar support |
|---|---:|---:|---:|---:|
| m11b | +0.478 | +0.625 | +0.304 | 2/13 |
| m11c | +0.142 | +0.195 | +0.206 | 13/13 |
| m11d | +0.163 | +0.217 | +0.290 | 13/13 |
| m11e | +0.059 | +0.213 | +0.018 | 13/13 |
| m11h | +0.156 | +0.230 | +0.193 | 13/13 |
| m11i | +0.042 | +0.142 | +0.243 | 12/12 |
| m11q | −0.010 | +0.135 | −0.257 | 13/13 |
| m11v | +0.191 | +0.228 | +0.287 | 13/13 |

The median for the matched FIRE-2 geometry falls from 0.167 dex at
0.5 kpc to 0.098 dex at 2 kpc. At 1 kpc, 93 of 103 eligible rings
give positive differences. The signs agree across all three meshes
for every eligible ring. All ten negative differences occur in m11q.
A spherical control instead gives positive differences in all 103
rings and a host median of 0.215 dex. The actual geometry matters
even at fixed radial acceleration. Restricting the sample to the
six Core systems gives 0.107 dex for the matched FIRE-2 geometry.

The original axis follows the neutral gas angular momentum inside
10 kpc. Using 5 kpc gives 0.120 dex at 1 kpc, with four individual
sign changes across 103 common radii. The gas axis in m11e rotates
by 80 degrees, so a single disc plane poorly represents this system.
The strongest median occurs in m11b, where only the first two radii
pass the separate stellar count test. The numbers are conditional
on the simulated matter distributions, the 20 kpc aperture and
250 pc smoothing. The rings and heights share particles. This is
a test of three-dimensional force geometry in a small simulation
sample. It supplies no observed preference between gravity laws.

## Reproduction

Array 1799590 stopped while checking the number of radial samples.
The original radial archive has 113 points per host. Commit f97e2499
checks every coordinate and selects the specified 13 radii. Grammar
1799603 completed all eight hosts in table order starting at index
zero. The [field calculation](tools/rar_fire_zforce.py) checked
spherical and flattened test potentials with a constant acceleration,
the periodic solver against an independent implementation and the
archived fields at 160 radii on each grid. [Job 1799616](tools/rar_fire_zsummary.py)
recomputed the four vertical totals and the selection from their
components. The [first host](results/rar_fire_zforce_1799603_0/planes.csv)
illustrates the archived per-grid inputs. No observed rotation data
or new cosmological outputs entered these jobs.
