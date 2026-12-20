# Can the outer acceleration test be repeated in FIRE-2 MHD+?

Neither clean host supplied a pair of outer radii matched in baryonic
acceleration. The primary test is inconclusive. A separate test at the
original four radii found a case in which the outer gas slope favoured
QUMOND even though the gas evolved in ΛCDM.

## Eligibility before comparison

We used the [committed protocol](fire_mhd_plan_2026-12-21.md) at 6d0cf95a
and [pinned snapshot 600](results/rar_fire_mhdpins_1797355/) in Grammar
1797355. The 20 kpc mass aperture must contain zero type 2 particles.
Counts below are from the public MHD+ runs. The five original single-file
Core apertures and m11q are separate.

| Host | Nearest coarse particle (kpc) | Within 20 kpc | Outcome |
|---|---:|---:|---|
| [m11a](results/rar_fire_coarse_1797373/census.csv) | 4.18 | 22 | Excluded |
| [m11c](results/rar_fire_mhdgas_1797358_1/audit.json) | 355.58 | 0 | Tested |
| [m11v](results/rar_fire_mhdgas_1797358_2/audit.json) | 390.19 | 0 | Tested |
| [m11b](results/rar_fire_coarse_1797417/census.csv) | 1.23 | 610 | Control excluded |

Grammar 1797358 stopped on contamination in tasks 0 and 3. We preserved
the [m11a](results/rar_fire_mhdgas_1797358_0/original.err) and
[m11b](results/rar_fire_mhdgas_1797358_3/original.err) errors. Separate
jobs 1797373 and 1797417 counted the particles without reading velocities.
Three and 179 coarse particles respectively lay within 10.25 kpc.
No force calculation was requested for m11a. Slurm cancelled the
dependent m11b calculation before it started. This excludes the
same-host MHD+ check. It does not change the original Core m11b result.

## Primary test

Grammar 1797369 tasks 1 and 2 both passed. Each host had twenty eligible
radii on all three grids. For [m11c](results/rar_fire_mhdfield_1797369_1/choices.csv)
only 0.75–2.75 and 0.75–3.75 kpc passed the match.
For [m11v](results/rar_fire_mhdfield_1797369_2/choices.csv) only
0.75–3.25 and 0.75–3.75 kpc passed. All four pairs lie too far in to test
the m11b outer reversal. No regular view passed at 1 kpc FWHM.
At 2 kpc one of eight views passed for m11c and none for m11v.
The residual ratio for the 45° view of m11c fell from 0.234 to 0.170
across the adopted 0.20 threshold as the beam broadened.

## Secondary test at fixed radii

The pairs are 7.75–9.75, 7.75–10.25 and 8.25–10.25 kpc.
[Grammar 1797452](results/rar_fire_mhdcompare_1797452/comparison.csv)
independently checked selection and recomputed the intrinsic slopes
by least squares from the acceleration fields. The slope is the
coefficient of log10(R_out/R_in) in D = log10(g_out/g_in). The gap is
the RMS difference in D between the circular models. Removing that
slope leaves the last column. The projected rows give medians over all
eight supported views, including irregular ones. The values below use
the 512³ grid in the 64 kpc box.

| Host | Comparison | RMS gap (dex) | After removing slope (dex) |
|---|---|---:|---:|
| m11c | Intrinsic | 0.00656 | 0.00044 |
| m11c | 1 kpc beam | 0.00491 | 0.00033 |
| m11c | 2 kpc beam | 0.00544 | 0.00033 |
| m11v | Intrinsic | 0.03720 | 0.00139 |
| m11v | 1 kpc beam | 0.02344 | 0.00033 |
| m11v | 2 kpc beam | 0.02052 | 0.00022 |

The intrinsic slopes for the total field and QUMOND are both negative
on every grid in [m11c](results/rar_fire_mhdfield_1797369_1/fixed.csv)
and [m11v](results/rar_fire_mhdfield_1797369_2/fixed.csv). The intrinsic
gaps span 0.00429–0.00675 and 0.03490–0.03720 dex, respectively.
For m11c the change in the gap with box size exceeds the residual
after removing the slope. We do not claim a precise local signature.

The one regular m11c view illustrates a risk. At 2 kpc FWHM and 45°,
the fitted gas slope is −0.1807, the QUMOND slope is −0.1802 and the
total-field slope is −0.2274 on the finest mesh. The RMS errors in the
three contrasts are 0.00161 dex for QUMOND and 0.00510 dex for the
total field. This ordering holds on all grids. Once the slope is free,
the total field gives the smaller residual on each grid. Over the
[twenty fitted rotation speeds](results/rar_fire_mhdfield_1797369_1/scores.csv)
the RMS errors are 15.21 km/s for the total field and 20.97 km/s for
QUMOND on the finest mesh. Even the better fit misses the gas motion
substantially. A smooth slope over a short interval can favour the
other model in a simulated ΛCDM galaxy.

These four radii were fixed before measuring these hosts. They fail
the primary baryonic match. Noiseless views of one galaxy cannot give
a population error rate. A future test should measure the false
preference rate with gas kinematics across different histories,
including variation of pressure support and noncircular flows.
No observed target velocities entered any of these jobs.
