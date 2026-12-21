# Gas redistribution and the angular resolution of mock rotation curves

The m11b response does not generalize at the two chosen radii. In seven
other FIRE-2 galaxies the sign varies and the magnitude falls by a factor
of at least 22 on the fine grid. In m11b itself, spatial smoothing can
reverse the sign of the projected difference between the two models.

## Intrinsic accelerations

We followed the [transfer plan](fire_gas_transfer_plan_2026-12-21.md)
at snapshot 600. We define D = log10[g(10.25 kpc) / g(8.25 kpc)] and
S = D(+) − D(−), with accelerations averaged over azimuth. The signs
label opposite redistributions of gas in ten annuli. The perturbation
conserves gas mass and both Newtonian baryonic accelerations on the
512³ mesh. The two radii have nearly equal baryonic acceleration only in
m11b. Stars and the native dark halo stay fixed. The Newtonian halo model
therefore has S consistent with zero by construction on this grid.

The table gives QUMOND S in 0.001 dex. The first column uses the m11b
pattern projected onto each galaxy's constraints. The second uses a
separate linear optimization in each galaxy, followed by two full
nonlinear field solutions. The last column is the one-sided linear rms
for uniformly oriented fractional changes with Euclidean norm 0.2 in
the allowed subspace. It measures sensitivity under a mathematical
choice of directions. It does not model the distribution of real flows.

| FIRE-2 host | Transferred S | Reoptimized S | Linear rms |
|---|---:|---:|---:|
| m11b (pilot) | 12.712 | 12.759 | 1.204 |
| m11c (MHD+) | −0.395 | 1.145 | 0.095 |
| m11d | 0.362 | 1.335 | 0.113 |
| m11e | −0.520 | 1.583 | 0.129 |
| m11h | 0.564 | 1.060 | 0.084 |
| m11i | −0.033 | 0.462 | 0.036 |
| m11q | 0.270 | 0.737 | 0.057 |
| m11v (MHD+) | 0.562 | 1.324 | 0.100 |

All other hosts belong to Core. The [intrinsic table](results/rar_fire_tracers_1799436/intrinsic.csv)
includes both controls. On 256³ in 64 kpc and 384³ in 96 kpc, every
QUMOND response keeps its sign. The largest absolute Newtonian halo
response is 0.000054 dex. The m11i response is particularly small.
All grids use periodic fields with a 20 kpc source aperture and 250 pc
Gaussian smoothing. Changing resolution and volume tests these choices
only over the sampled range.

We chose the [second test](fire_response_scale_plan_2026-12-21.md)
after seeing the transfer results. Even with reoptimization the pilot
has eight times the response of the next largest case. Geometry, gas
content and the use of fixed physical radii all differ between hosts.
We cannot assign the difference to a single cause. Grammar arrays
1799386 and 1799449 use the table order, starting at zero.
See the [first transfer](results/rar_fire_radtransfer_1799386_0/contrast.csv)
and [first optimization](results/rar_fire_hostgrad_1799449_0/sensitivity.csv).

## What the mock observations measure

We recover D from fitted circular speeds using g = V²/R. We use the
median of the paired differences S_Q − S_halo over eight viewing
azimuths at inclination 60°. The projected halo response can be nonzero
because emission from other radii contributes to each fitted velocity.
The 0.5 kpc annuli and the beam mix radii even at fixed brightness.

At 100 pc per pixel, the [regular views](results/rar_fire_tracers_1799436/summary.csv)
with varying brightness include all eight m11b views at both beam sizes.
No other host qualifies at 1 kpc. At 2 kpc m11c and m11h each add one
view. The outer m11i ring fails the effective neutral particle cut.
Grammar 1799405 failed a consistency check on flux fractions. Commit
7ec53207 changed the half-ring masks to floating point before convolution.
The replacement job 1799436 checked the original measurements and
both sides of the rings. Only the replacement enters this analysis.

[Beam scan](results/rar_fire_beamchange_1799459/beam.pdf) and
[values](results/rar_fire_beamchange_1799459/summary.csv) from Grammar
1799459. Each cell gives the median difference in dex with the number
of positive views in parentheses.

| Pixel | Brightness | 1 kpc FWHM | 2 kpc FWHM |
|---|---|---:|---:|
| 100 pc | fixed | +0.001847 (8) | −0.012863 (0) |
| 50 pc | fixed | +0.001823 (8) | −0.012967 (0) |
| 100 pc | varies with gas | +0.001982 (8) | −0.011413 (0) |
| 50 pc | varies with gas | +0.001904 (7) | −0.011539 (0) |

All four medians cross zero between 1.125 and 1.25 kpc FWHM. One
view at 1 kpc changes sign on halving the pixel size. For fixed
brightness the [additive breakdown](results/rar_fire_beamchange_1799459/mean.csv)
uses the mean over views. At 50 pc per pixel and 2 kpc FWHM, gas
less than 1 kpc from each ring in true cylindrical radius contributes
+0.00494 dex. Gas farther away contributes −0.01789 dex. The latter
dominates the measured difference. These are contributions to the
change in the fitted ratio under imposed gas redistribution.

The experiment supplies no observed model preference. It uses prescribed
circular speeds and static forces on simulated matter distributions.
A comparison with data should convolve both velocity and brightness
models with the measured beam before fitting the rings. The crossing
scale is specific to this pilot.
