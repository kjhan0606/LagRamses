# Group 480 L12 two-fluid initial-condition setup

Grammar 1763074 at 101890a9 checked the [configuration](work/music.conf) after the [L11 reader](../g480_hread_1762979/README.md) found no density clipping at redshift 99. This job only prepared the configuration. Job 1763079 was submitted at the same revision to generate the fields at /gpfs/kjhan/RAR_QUMOND/initial_conditions/g480_fluid12_1763079/work/music.conf. The runner compares both configurations before MUSIC starts.

The [L12 one-fluid reference](../g480_l12_1758504/README.md) supplies geometry and five cached noise fields. Private read-only copies are checked against the original manifest before and after MUSIC. Use the same z = 99 CAMB transfer table as the L11 pilot, 1LPT, separate gas and CDM velocities, and no local Lagrangian approximation. Expected storage for noise and 60 fields is 79,442,009,564 bytes with an 80 GiB budget. This is an IC generator with no simulation dumps or backups. The runner requests one CPU, 448 GiB and seven hours.

The [mass projection](../ngc1744_regions_1758353/README.md) concerns particle sampling within an assumed halo. The 12,001,280 traced fine sites include the padded region. Neither gives an observed final particle count in a galaxy. Verify the staged files with `sha256sum -c artifacts.sha256`.
