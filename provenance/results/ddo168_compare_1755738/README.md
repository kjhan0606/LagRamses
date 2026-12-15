# Can the sign of the DDO 168 bend difference be predicted robustly?

Grammar 1755738 at 6af5701 recomputed the three model contrasts directly from each radial acceleration table in all 32 settings. Agreement with stored values is within 1e-12 dex. This checks table consistency and leaves the solver assumptions shared.

[Comparison figure](products/comparison.pdf) · [Sensitivity table](products/effects.csv)

The plotted quantity is the log acceleration bend for QUMOND minus the bend for the same baryons plus the prescribed NFW halo. A negative difference means a lower relative middle acceleration under QUMOND. The top four rows use stellar M/L 0.5 and change box size or grid spacing. The remaining rows apply two literature log stellar masses on the 32 kpc, 256³ grid with either a recalculated halo (linked) or the baseline halo (fixed). Natural and robust are two weightings of the same H I observations.

At 46.5 degrees all tested differences are negative. At 63 degrees the 512³ values have opposite signs for the two weightings. Inclination and H I modelling must therefore enter any projected comparison. Treat DDO 168 as a development case. A sign alone cannot select a gravity law. The tests neither span a cosmological halo population nor model resolved gas motions or observational covariance.

[Baseline assumptions](../ddo168_field_1755705/README.md) · [Mesh and volume](../ddo168_refine_1755712/README.md) · [Stellar normalization](../ddo168_mass_1755727/README.md)
