# Newtonian control with baryons at q_PP

Grammar 1790597 ran a4625593 in 30 min 28 s. It completed nine
intervals with a fixed step of 0.0425 and saved step 8 at
a = 0.01007596192292711. The dump contains 47,607,589 leaf cells.
The minimum density and specific internal energy were 0.997394
and 1.6660 × 10⁻¹² in code units.

The control and [QUMOND](../peak_qpp_early_q_1790529/) use the
same input fields, expansion history and executable. The effective
namelist differs only in use_mond. In the two runs the RMS
accelerations over the whole box are 7.02787 × 10⁻⁸ and
6.41223 × 10⁻⁷ in code units, respectively. These amplitudes include
large-scale accelerations. They do not measure the internal gravity
of a galaxy or the change in the mass of gas inside the zoom.

The manifest full.sha256 refers to the raw rank logs and checkpoint
at /gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_early_n_1790597. Run
`sha256sum --strict -c artifacts.sha256` here for the compact files.
The 160-step control 1790674 depends on this result.
