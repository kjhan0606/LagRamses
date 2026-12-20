# How changing the baryons affects the comparison with FIRE-2

The [pressure comparison](dwarf_pressure_2026-12-21.md) used measured
baryon maps and dark matter drawn from different galaxies. We now
isolate the effect of that choice. This is an exploratory test of
intrinsic accelerations. Neither observed rotation curve entered the
analysis.

## Two comparisons at fixed physical radii

[Grammar 1799266](results/dwarf_swap_1799266/summary.json) used the
[original radial groups](dwarf_swap_plan_2026-12-21.md). We translated
the DDO 47 angular radii to 3.03–5.29 kpc at 5.2 Mpc and the DDO 133
radii to 1.12–2.80 kpc at 3.5 Mpc. S is the outer mean of log₁₀ g
minus the inner mean. A positive S means that the acceleration rises.
We define D as S for QUMOND minus S for Newtonian baryons and dark
matter. A positive D need not imply a rise in either model.

* We first used each [FIRE-2 galaxy](fire_halo_limits_2026-12-21.md)
  at snapshot 600 with its own stars, gas and dark matter. For
  QUMOND we used the three-dimensional field of those same baryons
  without dark matter. The static solutions use the same 20 kpc
  aperture. The forces are azimuthal means in the gas midplane.
* For m11b and m11q we also measured the dark acceleration directly
  from the particles. We held this force fixed when replacing the
  original baryons with the model of the target galaxy. We used
  m11b alone for DDO 133. The reference uses 104 pc Plummer smoothing.
  We repeated the comparison at 52 and 208 pc, with spherical
  enclosed mass and, for m11b, with a 114 kpc aperture. No halo
  particles responded dynamically to the exchange.

![Acceleration contrast before and after exchanging the baryons](results/dwarf_analogue_1799287/comparison.png)

[PDF](results/dwarf_analogue_1799287/comparison.pdf) ·
[Changes by component](results/dwarf_analogue_1799287/effects.csv)

Circles show the original galaxies on the fine grid. Blue lines cover
the other grids and an interpolation check. Squares use the same
baryons and the direct dark force. Orange bars show the substituted
baryons. Thin bars span all target maps and halo estimators, and thick
bars show the [reference discs](dwarf_radial_2026-12-21.md) with the
104 pc estimator. The bottom two galaxies use MHD+ physics and the
others use Core physics. The two panels reuse the same galaxies.

| Target radii | Dark force | Original D (dex) | D with reference disc (dex) | Change in QUMOND S | Change in Newtonian S with dark matter |
|---|---|---:|---:|---:|---:|
| DDO 47 | m11b | +0.080 | +0.143 to +0.145 | +0.076 to +0.080 | +0.013 to +0.015 |
| DDO 47 | m11q | −0.077 | +0.090 to +0.093 | +0.195 to +0.199 | +0.029 to +0.030 |
| DDO 133 | m11b | −0.069 | +0.098 to +0.141 | +0.179 to +0.233 | +0.012 to +0.022 |

These rows use the same direct dark force on both sides of the
exchange. The change in the QUMOND profile accounts for most of
the shift in D. In the last two rows the ordering reverses for every
tested target disc and dark force estimator. In the first row the
ordering stays the same. At the DDO 133 radii, D in all eight original
galaxies is negative, from −0.104 to −0.046 dex on the fine grid.
All grids give the same sign there. The original galaxies give both
signs at the DDO 47 radii. Changing from linear to cubic Hermite
interpolation shifts D by less than 0.00013 dex in either interval.

## Does the simulated galaxy have a comparable baryon distribution?

[Grammar 1799287](results/dwarf_analogue_1799287/summary.json) followed
the [profile comparison plan](dwarf_analogue_plan_2026-12-21.md).
For each fixed pairing we took the largest absolute difference
in log₁₀ g_bar at corresponding radii across the three meshes.
We then minimized this maximum over pairings. We did not combine
different target discs at different radii. The earlier job 1799277
stopped because the subset filter compared numeric flags to strings.
The successful job checked every subset size before reporting a minimum.

| Target | Pairings | Best among all eight (dex) | Best among original donors (dex) | Best reference disc with original donors (dex) |
|---|---:|---:|---:|---:|
| DDO 47 | 128 | 0.176 (m11q) | 0.176 | 0.177 |
| DDO 133 | 1,152 | 0.115 (m11q) | 0.471 | 0.526 |

[All pairings](results/dwarf_analogue_1799287/matches.csv).
No pairing passed at 0.03 or even 0.10 dex. Allowing an arbitrary
common acceleration multiplier gave 19 and 51 matches at 0.03 dex
respectively. None of those shape matches used the reference
discs with their original donors. The pair counts represent variants
of the same two target galaxies. They are not independent samples.

## Numerical and kinematic checks

All 16 combinations of galaxy and radial interval met the
[force and sampling requirements](results/dwarf_swap_1799266/rings.csv).
On the three meshes, all accelerations were positive, each force
changed by less than 5% under each numerical check, and every ring
had an effective neutral gas count of at least 100. We reproduced
the previous accelerations and effective counts at 160 tabulated
radii. These checks concern the simulation and the static solves.
They do not test how well the baryon maps reconstruct the sky.

For the native gas we measured the mean azimuthal velocity weighted
by neutral gas mass in 0.5 kpc annuli within 1 kpc of the midplane.
We did not reverse the sign of counterrotating rings. Both windows
in m11e failed the prograde condition. In m11b at the DDO 133
radii, S from uncorrected rotation is +0.086 dex, whereas the
simulated total force gives −0.039 dex. The rotation of this gas
does not reliably trace the sign of the force gradient. Overlapping
annuli and repeated windows are dependent measurements.
[Native fields and kinematics](results/dwarf_swap_1799266/native.csv)
· [Fixed dark forces](results/dwarf_swap_1799266/swaps.csv)

## Consequence for the RAR comparison

The fixed-halo test identifies the dark acceleration profile required
by a given observed disc. The reference DDO 133 models require the
difference between QUMOND and Newtonian baryonic acceleration to
rise by 0.076–0.127 dex. The direct m11b dark force falls by 0.041 dex.
The same halo with its original baryons gives the opposite ordering
of the two predictions. A comparison based only on similar stellar
mass can therefore give a misleading estimate of the ability to
distinguish gravity models. Before using a zoom as a counterpart,
report the radial match in baryonic acceleration as well as the
stellar mass. These data do not exclude ΛCDM or measure the frequency
of such galaxies in a cosmological population.
