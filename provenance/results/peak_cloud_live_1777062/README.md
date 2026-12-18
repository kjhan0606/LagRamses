# Live two-cell assignment in a four-rank QUMOND hydro test

Grammar 1777062 used the clean a7548a3a executable from 1777028 and
the staged L3 to L5 ICs of 1776522. The stellar and physical sink cloud
sides were both 1/16 of the periodic box, twice the L5 cell size. The
deck permits L10 but has high refinement thresholds above L5. The low
star formation threshold deliberately produces early sources. Metal
enrichment, channel-resolved feedback, cooling and AGN physics were
enabled. Dust and radiation transport were off. No dumps or backups
were written.

At the last after_native_birth inventory (index 8) the run had 73 star
particles and one physical sink. This is after the birth update, not
the checkpoint sampling phase of 1776522. Four regrids changed the
leaf count from 1016 to 1037, 1044, 1051 and 1065. The maximum reported
relative elliptic residual was 9.93e-10. The maximum absolute normalized
phantom imbalance was 1.50e-16 or less. The largest normalized change
in a gas inventory during remapping was 2.20e-16 or less.

The source assignment and remapping completed with these live particles.
All four regrids increased the net leaf count. The logs cannot show
how many parents the new rule alone saved from coarsening. The separate
1777049 synthetic test checks that mechanism. A forced coarsening and
migration comparison is still needed before using this in a large zoom.
