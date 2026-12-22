# Rotation profiles in the 25 comoving Mpc/h galaxy zooms

At 09:18 KST on 22 December 2026 the current matched 25 comoving
Mpc/h programme had six target regions. Both gravity solvers completed
the first gas update from z = 99 for G434, G451 and G470. These six
initialization runs wrote zero snapshots. For G1059, G487 and G503 the
paired production IC jobs 1802278, 1802632 and 1802633 were pending.

| Target | ΛCDM first update | QUMOND first update | ΛCDM first output job | QUMOND first output job | Stellar census | Rotation profiles |
| --- | --- | --- | --- | --- | --- | --- |
| G434 | 1802013 | 1802014 | 1803417 | 1803416 | 1805155 | 1807176 |
| G451 | 1801736 | 1801737 | 1801900 | 1801899 | 1805156 | 1807177 |
| G470 | 1801837 | 1801838 | 1802165 | 1802164 | 1805210 | 1807178 |

The paired runs use the QUMOND output scale factor for the first ΛCDM
output. The stellar census covers the later matched step-621 outputs
and the outputs at z = 39. Each new Grammar analysis job depends on
successful completion of its target's census. Together they will read
up to 12 snapshots and produce small JSON tables. They request 1 CPU,
4 GiB and 30 minutes each. The original simulations and dependencies
continue on their existing schedules.

At each epoch and in each model we select the most massive catalogued
stellar association with a defined centre and spin axis. The census
uses a 1 proper kpc linking length. We use 64 azimuths on each of six
rings with proper radii 0.25, 0.5, 1, 2, 4 and 8 kpc. The density-weighted
mean azimuthal gas velocity is measured relative to the stellar bulk
velocity. We also report the circular speed inferred from inward radial
gravity, cell widths, distinct leaves and overlap with the central cell.
These fixed radii supply preliminary profiles. The stellar mass ranking
alone does not associate the same descendant across models. Using the
profiles to compare galaxy rotation requires target identification,
a common resolved radial range, and verification that the sampled gas
traces a rotating galaxy. The catalogue reports whether an epoch lacks
stars or lacks a measurable stellar frame.

Grammar 1807172 (dfd826ee8) verified the empty result on the two
starless control snapshots. In a separate native snapshot the 78-star
association exercised the six new rings. At the three earlier validation
radii, the archived gas kinematics, radial gravity, circular speed and
leaf counts were reproduced exactly. This was a reader check on existing
files. See [the stellar ring test](../zoom_stellar_rings_1805335/),
[the older G434 run with failed thermal checks](../g434_verified_epoch_1791873/),
and [the current submission record](grammar.txt).
