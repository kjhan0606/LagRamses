# Gas near the second peak at the first common output

We use the [wide initial region](peak_r2_zoom_2026-12-21.md) and
the executables that passed the [startup tests](peak_r2_first_2026-12-21.md).
The peak was selected in the QUMOND parent at z ≈ 9. At z = 99 the
two calculations use common phases, different transfer functions
and different expansion histories. QUMOND uses the baryonic matter
content and a phenomenological Λ background.

## Execution

[Revision e94c8b34](tools/peak_r2_early.sh) enables the clock and
thermal sums in both models. We preserve gas physics, stellar
sources, metal enrichment, black hole and AGN settings from the
initial check. Dust and radiation transport are off. These very
early outputs cannot test the feedback cycle of a galaxy.

| Grammar job | MPI ranks | Output condition | Expected volume |
|---|---:|---|---:|
| QUMOND 1799678 | 16 | step 8, dt = 0.0425 in code units | 5–7 GiB |
| ΛCDM 1799679 | 8 | a = 0.01007596192292711 | 7–10 GiB |

Both use noutput = 1, tout = 10¹⁰⁰ and fbackup = 10⁹. QUMOND has
aout = 1.1, foutput = 8, and a limit of nine steps so the code
can write the step-eight snapshot. ΛCDM uses match_aout, foutput = 10⁹
and a limit of 16 steps. Each run has a two-hour wall limit, a
20 GiB storage allowance and 256 GiB of memory. Available disk
space was 89.9 TB. The audited files were

- `/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_early_q_F4oFS9K6/effective.nml`
- `/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_early_l_GqEnVP52/effective.nml`

[Analysis 1799703](peak_r2_gas_plan_2026-12-21.md) at c37d39ac
requires both jobs to pass their output checks. The apertures
use the same 33, 257 and 7,153 parent cells as the initial map.
They do not follow the gas through the box.

## Initial gas structure

[Grammar 1799709](results/peak_r2_bands_1799709/summary.json)
at 58bd6a20 decomposed the volume-weighted variance on L11 into
the variance of the parent means and the variance added by each
successive subdivision. The 7,153 parent cells contain 3,662,336
fine samples. Averaging each successive group of eight children
reproduced the native GRAFIC inputs with relative rms errors below
2.59 × 10⁻⁷. The [measurement](tools/peak_r2_bands.py) checks
orthogonality by summing the variances to the measured total.

| Field | Centred rms | L8 means | L9 detail | L10 detail | L11 detail |
|---|---:|---:|---:|---:|---:|
| QUMOND δb | 0.00013769 | 99.653% | 0.264% | 0.066% | 0.017% |
| ΛCDM δb | 0.071101 | 28.803% | 15.374% | 21.873% | 33.950% |
| Difference in δb | 0.071082 | 28.766% | 15.382% | 21.885% | 33.968% |
| QUMOND velocity (km/s) | 0.4262 | 99.714% | 0.218% | 0.054% | 0.014% |
| ΛCDM velocity (km/s) | 24.634 | 97.566% | 1.623% | 0.591% | 0.220% |
| Velocity difference (km/s) | 24.419 | 97.530% | 1.647% | 0.600% | 0.223% |

The normalized dot products between the two input fields are 0.137
for density contrast and 0.510 for velocity. They drop to 0.00090
and 0.156 for the L11 details alone. The [QUMOND](results/peak_r2_zoom_1799475/q/work/music.conf)
and [ΛCDM](results/peak_r2_zoom_1799475/l/work/music.conf) configurations
specify the same force_pnorm (3.14114237836 × 10⁻¹¹), spectral index
(0.965) and Gaussian phases. QUMOND uses one fluid and gas-only output.
The two velocity normalizations account for different expansion
histories. See the [parent transfer comparison](peak_transfer_budget_2026-12-21.md).

The common seed does not give two copies of the same density field.
Within parent cells lies 71.23 per cent of the initial variance of
the density difference but only 2.47 per cent of the variance of the
velocity difference. A smooth gradient also contributes to this
within-cell variance. [Grammar 1799725](peak_r2_draw_plan_2026-12-21.md)
at a1f0fd1a changes just the three refinement seeds and repeats
the two initial fields with the same new draw.
