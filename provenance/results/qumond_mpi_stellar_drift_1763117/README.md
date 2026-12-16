# Periodic stellar drift on a distributed QUMOND mesh

Grammar job 1763117 added a uniform y velocity to the earlier fixed periodic
fixture. The imposed velocity produces crossings during eight common-time
steps and serves as a numerical transport test. We verified that each existing
star retained its owner until the second gravity kick and retained its identity,
position and velocity through the subsequent exchange and stellar feedback.

With four ranks, 17 stellar trajectories changed base-grid ownership and eight
crossed the periodic boundary. With one rank, eight trajectories crossed the
periodic boundary. Both cases ended with 285 stars and the same metal return
over 939 stellar source updates. The maximum relative change in combined gas
and stellar mass was below \(1.8\times10^{-15}\). Both cases wrote zero snapshots
and backups.
