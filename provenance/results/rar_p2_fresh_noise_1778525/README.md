# Frozen mock decision thresholds with fresh noise

Grammar 1778525 completed with exit 0:0 in 2 min 53 s from revision 45bb980d. The job checked the corrected dense-fit input manifest, used the same fixed model predictions and reference library, and generated new pseudo-random noise, spin signs and survey ordering with seed 20261225 instead of 20261224. It applied the unchanged thresholds from [the corrected exploratory calibration](../rar_p2_axis_audit_1778429/). Independent explicit model slices reproduce every reported no-omission 16-pair choice count. The manifest verifies the inputs and outputs. No observed rotation velocities were used.

For original QUMOND mock surveys, the method selects QUMOND for 169/768 and 225/768 in the constant-SFR and formed-mass scenarios; the rest abstain. For original NFW mock surveys it incorrectly selects QUMOND in 16/768 and 12/768 respectively, selects NFW in none, and otherwise abstains. Four straight-control scenarios yield 5, 7, 4 and 13 gravity labels per 768 surveys. The complete counts are in `replicate.json`.

This is a fresh noise test, not a new galaxy sample or independent model library. The thresholds were chosen post hoc on an earlier set of mocks; the likelihood still uses the same prediction library, source assumptions and 16-pair integration. The observed error fractions do not establish general statistical coverage or sensitivity under different physical or observational systematics.

The full output, including `group_logs.npz` and the linked prediction library, remains at `/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_fresh_noise_1778525`. The job manifest verifies the full output; `archived.sha256` covers this compact copy.
