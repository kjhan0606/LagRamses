# Does SPARC cover the m11b acceleration range?

We searched the archived [SPARC mass models](https://astroweb.case.edu/SPARC/)
of [Lelli, McGaugh & Schombert (2016)](https://astroweb.case.edu/ssm/papers/AJv152n157.pdf).
The question concerns radial coverage and the Newtonian baryonic force.
The mass files also contain measured rotation speeds and errors. We read
only the radius and the three signed baryonic components. The sample
definition uses ancillary distances, inclinations, references and quality
flags. No measurement of the total rotation speed enters the selection.
Prior exposure matters. The indicator for the earlier 99-galaxy study
uses names only and cannot certify blindness outside that study.

## Two radii in the same galaxy

[Grammar 1797347](results/rar_p2_sparcout_1797347/counts.csv)
uses the [outer-pair definition](fire_m11q_kinematics_plan_2026-12-21.md)
with inner radius a > 7 kpc, b − a ≥ 2 kpc, positive radial gbar
and |log₁₀[gbar(b)/gbar(a)]| ≤ 0.03. The primary scan uses all
available outer radii. We also report the actual radial window of the
m11b experiment, b ≤ 10.25 kpc. Native SPARC radii need not coincide
with simulation rings. We do not interpolate or infer a force between
sampled radii. This is a two-point coverage test. The [earlier search
for local structure](results/sparc_matched_1753798/README.md) required
two disjoint triplets.

For each component we use V |V| / R, including outward contributions.
The nominal gas, disc and bulge coefficients are 1, 0.5 and 0.7.
The range for disc M/L is 0.3–0.7. We then allow gas scaling of
0.8–1.2 and finally bulge M/L of 0.5–0.9. These are sensitivity
ranges. Each coefficient applies to the entire galaxy. With positive
forces the two ratio constraints are linear in these coefficients,
so the corners suffice for a guarantee over the full box. We checked
the log ratios against both linear inequalities independently.

| Hosts with at least one pair | Geometry | Nominal | Disc range | Gas and disc | All three |
|---|---:|---:|---:|---:|---:|
| All 175, unrestricted outer radii | 105 | 28 | 15 | 10 | 9 |
| All 175, b ≤ 10.25 kpc | 50 | 6 | 4 | 2 | 2 |
| All 175, distance check | 89 | 18 | 9 | 3 | 3 |
| All 175, distance and angular checks | 34 | 1 | 1 | 1 | 1 |
| 45 nearby nonpilot galaxies, unrestricted outer radii | 15 | 5 | 3 | 2 | 2 |
| 76 outside the 99-galaxy study, unrestricted outer radii | 40 | 13 | 8 | 5 | 5 |
| 76 outside that study, distance check | 35 | 8 | 4 | 0 | 0 |

Nearby means distance ≤ 15 Mpc, inclination from 30° to below 70°
and quality 1 or 2. We exclude NGC 2403, NGC 7793 and DDO 154 from
the nearby sample. The distance check requires both lower radial
limits to hold at the catalogue distance minus its reported error.
For fixed angular profiles the squared component speeds and radii
scale with distance together. For the angular check we also require
a minor-axis gap of at least 60 arcsec at inclination plus its error.
This is a planning example for a circular 30 arcsec beam. It cannot
establish actual resolution, independence or dynamical equilibrium.

The only galaxy passing all three mass ranges and both checks is
UGC 07524 at 8.27 and 10.69 kpc. The separation along the projected
minor axis is 69.09 arcsec. Both radii exceed the inner cutoff,
but the outer one exceeds the original radial window. At nominal
mass the forces are 7.04 and 7.06 times the m11b reference below.
The worst mismatch over the box is 0.02363 dex. For independent
fractional force errors of either sign at both radii the remaining
guaranteed half-width is only 0.73 per cent. This follows from
(1 + e)/(1 − e) ≤ 10^(0.03 − worst mismatch). It is a tolerance,
not a measured error. [Swaters et al. (2009)](https://www.aanda.org/articles/aa/pdf/2009/03/aa10516-08.pdf)
also report a strong kinematic asymmetry. UGC 07524 and the other
nearby candidate UGC 00731 both appeared in the earlier population
analysis. Neither supplies an independent confirmation.

## The absolute acceleration matters

[Grammar 1797357](results/rar_p2_sparcscale_1797357/counts.csv)
uses the geometric mean of gbar at 8.25 and 10.25 kpc from the
[512³ m11b calculation](results/rar_p2_fireenv_1797313/profiles.csv),
8.282 × 10⁻¹³ m s⁻². This is a fixed reference. Allowing its mass
distribution, orientation or gas content to change would define a
different test. We ask whether both SPARC forces can fall within
0.03 dex of this level while matching one another to 0.03 dex.
We allow any common mass vector in the box, even for galaxies that
miss the nominal cut. UGC 00128 alone can reach the two individual
intervals separately. No galaxy passes all constraints together.

[Grammar 1797363](results/rar_p2_sparcnear_1797363/counts.csv)
keeps the within-galaxy tolerance at 0.03 dex. For every possible
pair it minimizes the larger absolute log offset of the two forces
from the fixed m11b scale. We normalize both forces by the reference
and use two linear programs with the same within-pair constraints.
One minimizes the larger force, the other maximizes the smaller force.
A matched pair that straddled unity would already satisfy the absolute
test. Where that test failed, the feasible region is convex and stays
on one side of unity. We therefore take the closer endpoint and
check feasibility at the reported offset and infeasibility 0.00001 dex
below it. This is a numerical bracket with the specified force model.

| Subset | Hosts admitting some within-galaxy match | Closest | Radii (kpc) | Offset (dex) |
|---|---:|---|---|---:|
| All | 36 | NGC 1003 | 23.67, 27.73 | 0.18255 |
| Outside the earlier 99 | 14 | F563-1 | 17.93, 20.10 | 0.36248 |
| Matched throughout the mass box | 9 | F563-1 | 17.93, 20.10 | 0.36248 |
| Original radial window | 13 | IC 2574 | 7.10, 9.10 | 0.44404 |

The UGC 00128 [marginal case](results/rar_p2_sparcnear_1797363/marginal.csv)
at 51.26 and 53.75 kpc fails even the within-pair criterion for
a common mass vector. NGC 1003 meets that criterion for some choices
only. Its nearest solution gives 1.498 and 1.522 times the target
at gas coefficient 0.8, disc M/L 0.3 and bulge M/L 0.5. These
parameters identify a bound. They are not estimates from data.

![SPARC coverage as a function of the absolute tolerance](results/rar_p2_sparcnear_1797363/coverage.png)

[Figure PDF](results/rar_p2_sparcnear_1797363/coverage.pdf).
Each galaxy enters each applicable curve once at its best pair.
The shaded band ends at 0.03 dex. The nearby sample excludes the
three pilot galaxies. The mass-range curve requires the two radii
to match throughout the box but optimizes their absolute scale
within the box. The curves overlap in membership.

## Varying the reference galaxy

[Grammar 1797376](results/rar_p2_sparcmass_1797376/counts.csv)
used the [nine joint stellar and gas normalizations and seven gas
prescriptions](fire_mass_uncertainty_2026-12-21.md) on all three
meshes. We allowed the common reference to range continuously from
5.556 × 10⁻¹³ to 1.259 × 10⁻¹² m s⁻², including gaps between
the calculations. We kept the 0.03 dex cut between the two SPARC
radii. The only four matches to that interval all belong to NGC 1003.
No such pair belongs to a galaxy outside the previous 99 or meets
the within-pair tolerance throughout the SPARC mass box.

The continuous range is a permissive check. A second check compares
each SPARC radius with its corresponding m11b radius, with the same
SPARC mass vector across all three meshes. We require a difference
of at most 0.03 dex at each endpoint on every mesh, and the original
within-pair cut. The comparison does not require equal physical radii
between galaxies. Grammar 1797409 considered only the four matches
to the continuous interval. This restriction could miss pairs when
the two endpoint accelerations differ, so the full analysis uses
Grammar 1797415 on all 254 within-galaxy matches.

The [joint solutions](results/rar_p2_sparcjoint_1797415/fits.csv)
again consist of four pairs. They combine 23.67 and 24.44 kpc with
27.73 and 28.60 kpc in NGC 1003. They share radii and are not
independent. Only the same_mass variant passes. That variant places
the entire gas mass of m11b in the spatial distribution of its
neutral-fraction proxy. It is a controlled redistribution. None of
the nine stellar and gas normalizations of the original profiles
passes. The NGC 1003 gas scale must lie at or below 0.877 and disc
M/L at or below 0.368. These are marginal upper limits across
the four pairs. Their extrema need not be attainable together.

The result limits the interpretation of a direct SPARC comparison.
Similar radial accelerations within a disc do not by themselves give
a counterpart to m11b. A galaxy outside the same acceleration range
can still test a prediction made for its own mass distribution. We
would need its three-dimensional baryon model, an independent estimate
of the surrounding field and a forward model of the measurement.
SPARC component curves alone do not specify the three-dimensional
QUMOND source. No halo or gravity model was ranked here.
