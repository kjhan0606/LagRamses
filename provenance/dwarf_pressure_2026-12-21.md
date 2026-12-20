# Pressure uncertainty and the normalization of dwarf rotation curves

We used the [DDO 47 and DDO 133 windows](dwarf_radial_plan_2026-12-21.md)
and [synthetic H I observations](dwarf_beam_2026-12-21.md).
We did not open either resolved rotation curve or velocity cube.
The numbers describe a finite set of predictions for two galaxies.
No observational likelihood or prior on the models enters this comparison.

## How a pressure correction changes the acceleration contrast

[Grammar 1799204](results/dwarf_pressure_1799204/summary.json) followed
the [dispersion plan](dwarf_pressure_plan_2026-12-21.md). All 25,600
mock curves had positive squared streaming speeds across the sampled
footprints. The two earlier tables agreed byte for byte. The independent
loop reproduced the 3,072 original constant-dispersion cases at the
nominal beam with zero change in either contrast.

At fixed gas height, we added σ² d ln Σ/d ln R + dσ²/d ln R to
the squared circular speed. We then measured the first cosine
coefficient after convolving the synthetic line emission with the
beam. We took S to be the difference between the outer and inner
means of log₁₀(V²/R). Positive S means that acceleration increases
between the two radial intervals.

| Galaxy | Model | Trials | Positive S before correction | Positive S assuming 8 km/s | Positive S with the true pressure term |
|---|---|---:|---:|---:|---:|
| DDO 47 | QUMOND | 800 | 770 | 800 | 800 |
| DDO 47 | FIRE-2 | 1,600 | 0 | 0 | 0 |
| DDO 133 | QUMOND | 7,200 | 6,696 | 7,200 | 7,200 |
| DDO 133 | FIRE-2 | 7,200 | 0 | 74 | 0 |

For the middle correction we applied −64 d ln Σ/d ln R in (km/s)²
at each ring centre. In DDO 133, changing the density smoothing
length at the same time increased the count of positive FIRE-2
contrasts from 74 to 111. All of these sign reversals disappeared
when both dispersion asymptotes lay between 7 and 9 km/s. Even with
the 6–10 km/s grid and the alternate smoothing length, the smallest
QUMOND contrast exceeded the largest transferred FIRE-2 contrast by
0.0133 dex in DDO 47 and 0.0098 dex in DDO 133. A cut at zero would
therefore lose information in this test. The gap depends on the
chosen haloes and pressure profiles.
[All corrections](results/dwarf_pressure_1799204/ranges.csv) ·
[Grid and velocities](results/dwarf_pressure_1799204/trials.npz)

## Shape and absolute speed

For a shape comparison, we allowed one speed multiplier per halo
curve. We minimized the maximum absolute log speed residual over the
seven rings of DDO 47 or ten rings of DDO 133. With the same disc and
pressure, the closest FIRE-2 curves required multipliers of 0.864
and 0.866. The corresponding Burkert curves required 0.998 and 1.002.
These values describe the closest examples, not typical fits.
[Pairs and scale factors](results/dwarf_pressure_1799204/closest.csv) ·
[Individual ring speeds](results/dwarf_pressure_1799204/witnesses.csv)

[Absolute-speed plan](dwarf_absolute_plan_2026-12-21.md) ·
[Distances](results/dwarf_absolute_1799226/offsets.csv) ·
[Closest pairs](results/dwarf_absolute_1799226/examples.csv) ·
[PDF](results/dwarf_absolute_1799226/absolute.pdf)

![How many mock QUMOND curves have a close halo prediction?](results/dwarf_absolute_1799226/absolute.png)

For each QUMOND curve we minimized the largest absolute difference
in the projected first cosine coefficient over all rings. There is
no rescaling here. Each halo curve must fit every ring with the same
parameters. The solid lines share all disc and pressure inputs.
Dashed lines allow a different dispersion profile and density
smoothing length for the same disc. Dotted lines allow both disc
and pressure to vary. The percentages count model variants on this
specific grid. They do not estimate the incidence of these haloes.

Grammar 1799223 stopped while assembling its example table because
the galaxy identifier appeared twice. [1799226](results/dwarf_absolute_1799226/summary.json)
wrote one row per radius and checked the normalized comparison by
computing every pairwise log speed ratio within each curve. Half the
largest difference between these ratios gives the minimax log error
after a free normalization. The largest discrepancy between the two calculations
was 4.4 × 10⁻¹⁶ or less in natural log speed.

| Galaxy | Halo | Smallest maximum difference (km/s) | Median (km/s) | Within 1 km/s | Within 2 km/s |
|---|---|---:|---:|---:|---:|
| DDO 47 | FIRE-2 | 2.365 | 4.906 | 0/800 | 0/800 |
| DDO 47 | Burkert | 0.252 | 0.546 | 600/800 | 800/800 |
| DDO 133 | FIRE-2 | 3.324 | 4.654 | 0/7,200 | 0/7,200 |
| DDO 133 | Burkert | 0.275 | 1.590 | 1,463/7,200 | 5,023/7,200 |

These rows share all disc and pressure inputs. DDO 47 can choose
either m11b or m11q at each trial, while DDO 133 uses m11b alone.
Each comparison uses one halo over the entire curve. If the disc
and pressure prescriptions can differ, the smallest maximum difference
for FIRE-2 falls to 1.290 and 1.634 km/s. With reference discs
alone, even allowing different reference inputs, it is 4.810 and
2.833 km/s. The tolerances above are illustrative. Changing geometry
also changes how a given sky field would be sampled.

## What these differences can establish

The dark forces came from two specific FIRE-2 zooms whose discs
formed with other baryons. The [Burkert control](dwarf_radial_2026-12-21.md)
uses the donor aperture mass but adjusts its core radius to match
the inner QUMOND acceleration before projection. Its close agreement
measures a degeneracy. It has no independent predictive status.
No comparison here measures the frequency of such cores in ΛCDM.
The next physical constraint is the distribution of inner dark forces
at fixed baryonic properties in independent hydrodynamic zooms.
A test against measured velocities also needs uncertainties in the
gas pressure, disc geometry, noncircular motions and correlated ring
errors. A sign change by itself is insufficient.
