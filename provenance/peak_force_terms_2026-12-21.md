# Which change accounts for the difference in peculiar acceleration?

We compare the two 100 comoving Mpc/h gas calculations at the same
expansion factor. They began with the same Gaussian noise. Their
[signed transfer functions](peak_transfer_budget_2026-12-21.md) differ.
The baryon-only QUMOND calculation uses a GR transfer and an adopted
Λ background. These initial conditions are phenomenological.

We use the inward projection A of the relative peculiar acceleration.
Subtract the gas centre of mass and mean acceleration inside each
sphere. Average the negative dot product of relative position and
relative acceleration with mass weights and divide by the rms radius.
A can have either sign. The comparison is at fixed comoving position.
It measures infall on the parent grid, without identifying galaxies
or following individual gas elements.

## Eight calculations per aperture

The [analysis plan](peak_force_terms_plan_2026-12-21.md) distinguishes
three changes. First change the gas density that sources the field.
Next switch from Newtonian gravity with the actual ΛCDM dark field
to QUMOND without that field. Finally switch the gas mass weights
of the measurement. The second change combines the force law and
the removal of dark matter. When changing the gas source only, we
hold any dark field fixed in physical units. These mixed calculations
are instantaneous force tests.

Let Δ be A in QUMOND minus A in ΛCDM for their respective evolved
states. For each position we compute the incremental difference
from each change in all six orders, then average over orders. These
three contributions sum to Δ. For each term X we report the signed
projection Σ XΔ / Σ Δ² within a sample, as well as the rms in
acceleration units. The projections sum to one. An opposing term
can have negative projection, and a term can exceed unity when
others cancel it. The results describe an accounting convention,
with the ordering sensitivity tabulated separately.

## Results near z = 49

[Grammar 1799360](results/peak_force_terms_1799360/summary.json) ran
[the force calculation](tools/peak_force_terms.py) at 6ef60144 on
the 256³ parents at a = 0.02000715729523397. The QUMOND field agrees
with the saved vector field to a relative L2 error of 1.44 × 10⁻¹⁴
or less. All 620 repeated aperture measurements at the 56 late
maxima and six pilots agree within 2.14 × 10⁻²⁶ m s⁻².

[Grammar 1799391](results/peak_force_share_1799391/checks.csv) used
[an independent check](tools/peak_force_share.py) at d66f5e21.
Expanding the eight states and sharing each interaction equally
among its inputs reproduces the six-order projections. The bars
below span the orders and the points give the averages. This range
measures how the result changes with the order of substitution.
It has no confidence level. The weight term is omitted from the
figure and included in the [full table](results/peak_force_terms_1799360/groups.csv).

![Gas and gravity projections at two radii](results/peak_force_share_1799391/terms.png)

For the 8,192 random positions, the radii enclose 33 and 257 cells.
The rms values below use units of 10⁻¹² m s⁻².

| Radius | rms Δ | Gas (%) | Gravity and dark matter (%) | Range over orders (%) | Weights (%) |
|---|---:|---:|---:|---:|---:|
| 2 Δx | 3.588 | 37.53 | 62.47 | 38.51–86.41 | −0.0016 |
| 4 Δx | 5.589 | 37.33 | 62.65 | 38.84–86.45 | +0.0251 |

Both ranges cross 50 per cent. The ordering determines which
contribution is larger. With uniform volume weights, the gravity
projections are 62.47 and 62.66 per cent. Holding the ΛCDM gas
fixed and switching the force prescription gives the opposite sign
from the same switch on QUMOND gas at 946 and 867 random positions.
Using the corresponding gas mass weights gives 945 and 860.
The response depends on the gas distribution even when both
measurements use exactly the same weights.

## Can we match the Newtonian gas acceleration?

Require both Newtonian gas projections with uniform weights to be
positive. Compare their base-ten logarithms at the same position.
The last column relaxes the planned tolerance as a sensitivity test.

| Position selection | N | 2 Δx within 0.03 dex | 4 Δx within 0.03 dex | Both within 0.03 dex | Both within 0.10 dex |
|---|---:|---:|---:|---:|---:|
| Random | 8192 | 13 | 15 | 0 | 6 |
| Initial ΛCDM peaks | 13610 | 0 | 1 | 0 | 0 |
| Initial QUMOND peaks | 54 | 0 | 0 | 0 | 0 |
| QUMOND peaks selected near z = 9 | 56 | 1 | 0 | 0 | 0 |

At the initial ΛCDM peaks, Δ is positive in 0 and 2 cases at
the two radii. At the initial QUMOND peaks it is positive in 31
and 34 cases. These samples condition on different density fields.
Do not pool them or infer a preference for a model from these counts.
Even the random sample supplies no joint matches at the chosen
tolerance. Equal seeds and fixed coordinates alone therefore give
no usable two-radius control for this realization. The identical-gas
force tests above remain possible at every position.

These are accelerations on a cosmological grid. They cannot establish
a galaxy RAR or a difference in rotation curves.
[Grammar 1799366](peak_force_regions_2026-12-21.md) used the same
code at 6ef60144 after the paired gravity checks in 1798833.
The table above uses only the early epoch.
