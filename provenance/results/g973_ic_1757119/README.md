# Group 973 two-fluid initial conditions at z = 99

Grammar job 1757119 used revision 52cb2c3a. It completed in 11 min 45 s. The parent, input and artifact hashes were rechecked before archiving. The [configuration](g973/music.conf) sets first-order displacements, separate baryon and CDM fields, a 25 h⁻¹ Mpc box and levels 8 through 12. The noise and GRAFIC files remain under `/gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_g973_l12_1757119`. The directory occupies about 7.1 GiB. This archive contains records and configuration only.

The target comes from the [high stellar mass-to-light ratio test for DDO 47](../dwarf_zoom_regions_1757092/README.md). The coarse count crosses the selection threshold when the centre changes. Its use here tests preparation of a zoom region. It carries no statistical weight as an observed galaxy match.

## Measurements

* All 989 parent cells fit the shifted ellipsoid. At level 12 the 308 × 372 × 350 rectangle contains 14,863,032 marked sites. The 4,050,944 traced sites have at least four complete layers before displacement. The [membership check](../dwarf_trace_members_1757133/README.md) gives 2,015,232 sites for the 492 parents common to all five estimates of the virial sphere. The interpolated mass estimate in the JSON uses a different definition. Neither measures final membership.
* The minimum raw gas density contrast across all five rectangles is −0.476545. No cell has nonpositive gas density. On each level ic_pvar_00001 equals ic_refmap. Keep the refinement flag separate from metallicity when preparing an enriched gas run.
* All 16,777,216 base noise samples agree exactly after registering the shift. At level 9 the 7,912 traced samples have correlation 0.997756 with the 512³ parent, versus 0.010253 for the one-cell x offset. The relative RMS difference is 0.0670. This comparison does not establish identical small-scale modes.
* The mean base gas contrast is −7.88 × 10⁻¹⁴. The three transfer-scaled comparisons to gas density have positive cross power in all seven bands. The smallest correlation is 0.99982. At 12.06–16.08 h Mpc⁻¹ the three gains fall to about 0.9712. These tests compare relative signs and responses. Absolute power and late-time force convergence require separate checks.

[Coverage](audit.json) · [Gas and noise](gas_and_phase.json) · [Mode measurements](density_velocity.json) · [File hashes](artifacts.sha256)
