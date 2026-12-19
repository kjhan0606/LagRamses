# Which stellar sources do the early zooms specify?

Grammar 1791627 compared the HDF5 stellar model records of
[ΛCDM](../peak_qpp_early_l_1790530/) and
[QUMOND](../peak_qpp_early_q_1790529/) at q_PP. The runs share
a = 0.01007596192292711. The first 5,458,255 values agree exactly.
Only ΛCDM contains the extra 1,593 values. The first seven values
and the length match the [Population III v2 record](../g434_popiii_identity_v2_1767075/).
These two snapshots contain no stars or sinks, as verified by their
original gas and particle inventories. The null birth-time entries in
summary.json indicate that the optional dataset was unavailable.

The ΛCDM binary in 1790530 links the diagnostic build 1772767 to
the stellar object of 1772756. Its source model includes the zero
metallicity table. The QUMOND binary in 1790529 omits this extension.
In 1791611 the new ΛCDM reader restored the initial level of 14, the
AMR hierarchy and hydro variables, then rejected the checkpoint at the
stellar identity check. Its build 1791577 lacked the extension. The
restart wrote no new snapshot. The original checks remain in force.

The difference concerns the stellar source prescription used after star
formation starts. Neither gravity model requires a different choice.
Use matched stellar builds from the initial conditions for an experiment
that includes star formation. Do not add the extension to existing
QUMOND checkpoints or remove it from ΛCDM snapshots. This measurement
only covers the two specified files and cannot demonstrate equivalence
of later stellar populations. Verify the compact record with
`sha256sum --strict -c artifacts.sha256`.
