# Selecting a local change of slope without using the rotation curve

We applied the [fixed comparison](fire_mwtest_plan_2026-12-21.md)
to the eight previously studied FIRE-2 galaxies. All eight native
haloes give the same sign as QUMOND at the selected radius with a
1 kpc step. The neutral gas gives the opposite sign to the native
force in m11c and m11i. In six of eight cases its discrepancy from
the native field exceeds the model separation. This comparison
uses the intrinsic streaming speed, before any instrumental response.

![Rotation, acceleration difference and local contrasts](results/rar_fire_mwbase_1799890/curves.png)

[PDF](results/rar_fire_mwbase_1799890/curves.pdf) ·
[Radial profiles](results/rar_fire_mwbase_1799890/curves.csv) ·
[Selected features](results/rar_fire_mwbase_1799890/features.csv) ·
[Galaxy summaries](results/rar_fire_mwbase_1799890/summary.csv)

The grey band spans the six fixed outer rings. The dashed vertical
line gives the strongest baryonic departure from a local power law
within 3.25–15.75 kpc. The contrast axis is linear through ±20 in
the plotted units and logarithmic beyond. Gas points require positive
mean rotation and 100 effective neutral gas elements in each
contributing ring. No selection on dynamical regularity was imposed.
The gas weights use mass times neutral hydrogen abundance.

## What sets the amplitude?

For a positive acceleration g, let g₀ be the power law joining the two
values at R ± 1 kpc, evaluated at R. Define C(g) = log₁₀(g/g₀).
At the central ring each logarithmic contrast removes a constant
normalization and any power law in radius. Thus C(g) = 2 C(V).
Select the largest absolute C of the baryonic field on the fine grid
before evaluating the other contrasts. This definition also responds
to smooth changes of slope. A selected radius does not by itself
identify a gas ring or a spiral arm.

| Galaxy | Radius (kpc) | Baryons | Native | QUMOND | Gas |
|---|---:|---:|---:|---:|---:|
| m11b | 3.75 | 45.6 | 10.0 | 31.7 | 3.9 |
| m11c | 3.25 | −43.0 | −5.8 | −40.5 | 19.4 |
| m11d | 3.75 | −17.6 | −6.1 | −19.9 | −345.8 |
| m11e | 4.75 | 38.8 | 19.7 | 26.3 | 408.8 |
| m11h | 3.25 | 31.3 | 23.6 | 20.3 | 15.9 |
| m11i | 3.75 | 32.4 | 22.6 | 23.0 | −18.1 |
| m11q | 3.25 | 26.2 | 12.9 | 13.7 | 127.7 |
| m11v | 9.25 | 33.3 | 13.9 | 21.1 | 48.3 |

Contrasts are in 0.001 dex. At 2 kpc we use the original centres.
The native sign then differs from QUMOND in m11c, and m11e lacks
a usable gas estimate. At 1 kpc the sign of each native and QUMOND
contrast survives all three meshes. The largest fractional change
among their three contributing force samples, including baryons,
is 2.05% or less.

As an exploratory check write the total field T as B + D, where B
is the baryonic Newtonian field. D denotes the halo contribution
or the QUMOND excess. With the same interpolation convention,

    C(T) = log₁₀[(B₀ + D₀)/T₀]
         + log₁₀[(B + D₀)/(B₀ + D₀)]
         + log₁₀[(B + D)/(B + D₀)].

The first term measures mixing of unequal power laws. The second
adds the baryonic feature, and the third adds the change in the
extra field. This ordering defines an accounting identity. It does
not identify a causal response of the halo to a perturbation.

In m11c the last term is +0.0104 dex in the native field and −0.0268
dex in QUMOND. The halo partly compensates the baryonic depression,
while the QUMOND excess deepens it. The separate algebraic estimate
using the same interpolation function and the mean radial baryonic
field gives −0.0253 dex, compared with −0.0405 dex from the full
solution. The gas has the wrong sign to trace this signal.

## Provenance

[Grammar 1799879](tools/rar_fire_mwbase.py) used the original fields
and derived streaming velocities from the archived particles.
[1799890](tools/rar_fire_mwcompare.py) added the decomposition,
the algebraic control and offsets within ±1 kpc. The original
radial tables, galaxy summaries and common feature columns match
byte for byte. The acceleration and velocity versions of the
contrast agree to 10⁻¹² dex. These eight galaxies informed earlier
tests. Their signs and amplitudes are descriptive.
