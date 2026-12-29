# A common final field leaves different radial gas velocities at 20 Myr

The gas in the gradual history moves outward faster at large radii.
Averaged over the outer three rings, the difference between gradual
and rapid forcing is +0.647 km/s in radial velocity and −0.084 km/s
in azimuthal velocity. The radial difference grows from −0.011 km/s
at 2.35 kpc to +0.738 km/s at 5.88 kpc. Both discs spent the last
10 Myr in the same imposed field. At the endpoint the difference in
the radial variation of their RAR residuals is below 0.0005 dex for
all three ways of sampling the forces.

[Profiles in four panels](response.pdf) · [Differences at each radius](profiles.csv) ·
[Branch statistics](summary.json)

## Which comparisons address the history?

All three calculations used the same gas density, pressure, velocity
and stellar profile at time zero. Starting at 0.003 a₀, the imposed
Newtonian field rose to 0.03 a₀ over 0–10 Myr in the slow branch
and over 8–10 Myr in the fast branch. Both followed the same cubic
curve scaled to their respective intervals. The third disc stayed
in the weak field. These times were chosen for an experiment with
a DDO 154 mass model. They were not measured in G451.

| History and Grammar job | Field integral (a₀ Myr) | vR at 5.88 kpc (km/s) | vφ at 5.88 kpc (km/s) |
| --- | ---: | ---: | ---: |
| [Slow, 1895066](../iv_ramp_1895066/final.csv) | 0.465 | 2.757 | 44.287 |
| [Fast, 1895065](../iv_ramp_1895065/final.csv) | 0.357 | 2.019 | 44.384 |
| [Weak, 1895067](../iv_ramp_1895067/final.csv) | 0.060 | 0.020 | 44.490 |

The field integral is the time integral of the imposed external field.
The internal acceleration follows from the QUMOND solution for the
evolving disc. Its time integral must be measured separately. The slow
branch starts earlier and has greater total exposure. This comparison
therefore cannot isolate the rate of change or demonstrate lasting
memory. The imposed uniform field has no tidal gradient.

## Relation to the RAR

For each run we subtract the mean log RAR residual over the inner
three rings from the corresponding mean over the outer three to form
D. The following table gives the differences of D for each pair,
using the midplane median for gravity. Gas velocities use mass weights.
Positive radial velocity points outwards.

| Difference | Outer ΔvR (km/s) | Outer Δvφ (km/s) | ΔD from gravity (dex) | ΔD from rotation (dex) |
| --- | ---: | ---: | ---: | ---: |
| Slow minus fast | +0.647 | −0.084 | −0.000487 | −0.000280 |
| Slow minus weak | +2.530 | −0.184 | −0.149152 | −0.000092 |
| Fast minus weak | +1.883 | −0.101 | −0.148665 | +0.000188 |

Comparisons to the weak control include a change of present field.
They give nearly the same large gravitational shift in D. For slow
minus fast, weighting the force through the gas layer gives −0.000450
dex from gravity and −0.000459 dex from rotation. In the figure each
lower panel instead shows the change in the residual at each radius.
The CSV uses the units and suffixes described for the
[earlier comparison](../iv_history_1895087/README.md).

## Numerical scope

Each run reached 20 Myr in 200 steps of 0.1 Myr. We checked all 201
force evaluations, including the one after the final dump. The relative
gas mass changes at the endpoints are below 3 × 10⁻¹⁶. The relative
L2 differences between the saved force and a fresh discrete solution
at the saved density are below 0.00023. The saved force precedes the
last gas update. The profiles use the recomputed field.

[Replay 1895141](../iv_path_1895141/) reproduced the profile table
and the JSON summary byte for byte. This checks the analysis.
[Time resolution and energy diagnostics](../iv_ramp_1895121/README.md)
require the separate 400-step evolutions. All of these tests use
adiabatic gas and fixed stars on a periodic 128³ mesh. No result here
establishes an observable difference between ΛCDM and QUMOND, a
cosmological field history, or the rotation curve of a relaxed disc.
