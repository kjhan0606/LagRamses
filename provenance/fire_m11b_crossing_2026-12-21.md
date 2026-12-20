# Radial acceleration in the gas layer of FIRE-2 m11b

The sign of the radial change survives gas weighting. Exact equality
of the two baryonic accelerations depends on how we sample the disc.
This is a test of a measurement in one simulated galaxy. We previously
examined its kinematics and [midplane forces](fire_equal_acceleration_2026-12-21.md).
The [plan](fire_m11b_crossing_plan_2026-12-21.md) fixed the pairs,
tracers, widths and search interval before this test.

## Fixed radii

The entries give 100 × (outer / inner − 1) in per cent. We divide
the weighted mean of −R g_R by the weighted mean radius. We use the
same denominator for the squared mean azimuthal speed and for each
estimate from the radial momentum equation. We use all gas, half-widths
of 1.5 kpc radially and 6 kpc vertically, and a 512³ grid in 64 kpc.
The time derivative uses the last 2.218 Myr.

| Centres (kpc) | Baryons | Baryons + DM | QUMOND | Rotation | Steady | With time derivative |
|---|---:|---:|---:|---:|---:|---:|
| 7.75 to 9.75 | −4.48 | −17.15 | +4.31 | −14.75 | −15.37 | −16.34 |
| 7.75 to 10.25 | −4.62 | −20.62 | +5.84 | −18.52 | −18.53 | −19.86 |
| 8.25 to 10.25 | −1.72 | −16.53 | +5.84 | −14.95 | −14.30 | −15.86 |

For the last pair, the [effective radii](results/rar_m11b_cross_1798414/profiles.csv)
are 8.275 and 10.237 kpc. The two normalized windows share 3.69% of
their weight, measured by the sum of the smaller weight at each gas
position. The effective counts are 48,486 and 51,651. Neither count
measures the number of independent force samples. The longer interval
and quadratic time estimates give −15.98% and −15.74%. The gas follows
the decline of the total Newtonian field. These numbers describe
accelerations. They cannot be read as changes in circular speed.

![Gas acceleration and the search for a second radius](results/rar_m11b_sampling_1798436/contrast.png)

[Figure PDF](results/rar_m11b_sampling_1798436/contrast.pdf).
Panel (a) uses all gas. The crosses include the short time derivative.
Panel (b) compares two weightings at the same vertical half-width of
6 kpc. The maximum inner baryonic acceleration exceeds the outer value
in each case. A negative minimum therefore brackets a crossing. The
vertical dotted line marks the chosen radial half-width.

## Why the midplane match changes

We kept the mass distribution and both potentials fixed. We first
sampled the azimuthal mean in the midplane at each of the two centres.
We then averaged this profile at the actual gas radii and with the
same weights as in the final windows. Next we sampled the midplane at
the azimuth of each gas element. Finally we sampled its actual height.
These steps change where we evaluate the force. We never flatten the
source density. The increments depend on the order of these steps.

| Sampling at 8.25 and 10.25 kpc | Baryons (%) | Baryons + DM (%) | QUMOND (%) |
|---|---:|---:|---:|
| Midplane rings | −0.023 | −16.855 | +7.413 |
| Gas radii | −0.759 | −16.460 | +6.767 |
| Gas radii and azimuths | −0.901 | −16.502 | +6.664 |
| Gas positions in three dimensions | −1.724 | −16.530 | +5.843 |

[Grammar 1798436](results/rar_m11b_sampling_1798436/sampling.csv)
recovered the direct gas results for all 48 fixed comparisons on this
mesh. Changing the radial sampling from 1/64 to 1/32 kpc and the angular
sampling from 512 to 256 directions changed the radially averaged
contrast by at most 0.00061 percentage points. The changes due to
radial averaging and height each exceed the change due to azimuth
for the pair in the table.

## Crossings and numerical checks

[Grammar 1798414](results/rar_m11b_cross_1798414/census.csv) searched
101 inner centres from 7.75 to 9 kpc and refined each sign change
against the value at 10.25 kpc. The primary search found no crossing.
The smallest sampled excess was 0.213% of the outer baryonic value.
Across three uniform and two adaptive meshes the minimum ranged from
0.043% to 0.247%. Such small margins make exact equality sensitive to
the measurement. A bracket search can miss tangencies.

The [pairs](results/rar_m11b_cross_1798414/pairs.csv) on the fine
uniform grid include 12 matches among 16 window and tracer choices.
Only two reach a separation of 2 kpc in both nominal and effective
radius. Both use the neutral fraction and a radial half-width of
0.5 kpc. At a vertical half-width of 3 kpc the effective separation
exceeds 2 kpc on all five meshes. At 6 kpc it falls below 2 kpc on
some meshes. A separate continuity equation would be needed to treat
neutral gas as a conserved tracer. We keep the primary all-gas result.

All 240 fixed comparisons across the five meshes give a rise in QUMOND
(+3.88 to +7.73%) and a decline in Newtonian gravity with dark matter
(−20.87 to −15.40%). Only the 7.75 to 10.25 kpc pair maintains an
effective separation of at least 2 kpc throughout. These are repeated
measurements in m11b. They cannot supply a population significance.

- [Grammar 1798367](results/rar_m11b_past_1798367/) reproduced 216
  earlier integrals from snapshots 598 and 599. We used the same
  [frame and gas equation](fire_core_momentum_2026-12-21.md) at 600.
- Compiled lagRamses runs [1798376_8](results/rar_m11b_leaf_1798376_8/)
  and [1798376_9](results/rar_m11b_leaf_1798376_9/) used the original
  baryons and added dark matter to a separate Newtonian solve. The
  baryon-only solutions reproduced the archived fields exactly.
  We ignored the extra QUMOND solution on the total density.
- We used the force at the centre of the leaf containing each of
  204,953 gas elements, with the original radial unit vector and lever
  arm. Two extra evaluations of the uniform solution at those centres
  isolate the effect of sampling. They contribute no new meshes.
  The [maximum absolute differences](results/rar_m11b_sampling_1798436/progress.txt)
  in the fixed QUMOND contrasts relative to direct uniform interpolation
  were 0.046 and 0.188 percentage points or less at finest widths of
  250 and 125 pc. The second bound is larger. These tests establish
  sign stability here and leave the accuracy near AMR boundaries open.

The mass aperture is 20 kpc and the Gaussian smoothing length is
250 pc. Both force estimates use the same final FIRE-2 mass map in a
periodic box without an imposed external field. Only the ΛCDM trajectory
supplies gas velocities. The continuum reconstruction lacks the native
face fluxes. No observational velocities were used. For an independent
test, fix radial windows from the baryonic map and resolution before
examining the velocities. Report the baryonic mismatch alongside the
signed contrast. Do not narrow a window after seeing the result to
recover an exact crossing.
