## The calibrated q_PP comparison at z ≃ 84.47

[Grammar 1790654](../peak_qpp_lsegment_1790654/) took 63 ΛCDM
steps and reached a = 0.01169987779057893. The step-160 QUMOND output
has a = 0.011699877790578905. The ΛCDM box contained 49,970,817 CDM
particles and 52,055,781 leaves. The maximum recorded gas mass drift
was 5.39 × 10⁻¹⁰. These counts cover the full hierarchy, not a galaxy.

We archived the [gas contrasts](../peak_contrast_terms_1790705/),
[contraction](../peak_shell_contraction_1792223/),
[centre sensitivity](../peak_shell_offset_1792234/) and
[angular momentum budget](../peak_spin_budget_1794113/).
The gas impulse calculation 1793615 failed the velocity projection
identity in 166 of 804,288 components. The largest failing difference
was 1.21 × 10⁻⁹ m s⁻¹. [Job 1795251](../peak_gas_impulse_1795251/summary.json)
used extended precision in the projections of the start, end and
change separately. It passed the original tolerances. Both calculations
use the same simulation outputs.

Within 40 L14 cells of the chosen point the rms difference in peculiar
velocity between QUMOND and ΛCDM reached 4.172 km s⁻¹ after removing
the mean. The starting difference, scaled by a₀/a₁, projected onto
the final difference with coefficient 0.741. Removing a linear
velocity gradient as well gave 2.535 km s⁻¹ and 0.805. These
coefficients are normalized dot products. They do not measure a
fraction of explained variance. Approximating the change with
gravity alone gave a relative rms error of 36.8% after mean removal.
Including advection and pressure reduced it to 8.17%. The calculation
follows fixed comoving cells using two epochs. These results concern
prestellar gas with different initial transfer functions.

[Job 1795252](../peak_zoom_align_1795252/zoom.csv) restored the
comparison that 1795090 could no longer run. At radius 40 the
direction cosines between the mean-subtracted QUMOND and ΛCDM
vectors rose from 0.664 to 0.686 for acceleration and from 0.479
to 0.572 for peculiar velocity. In the second output the respective
QUMOND to ΛCDM rms ratios were only 0.0148 and 0.0115. These are
correlations across all components and positions at this one site.
