# Dwarf parent checkpoint identity check

Job 1773806 read the first two runtime checkpoints of Grammar 1756863
at a = 0.36907243 and 0.49443039. Each file contained all 134,217,728
one-fluid identities exactly once. All masses were equal to 1/512³ in
code units. All positions were in the periodic unit cube and all velocity
components were finite.

We compared 131,072 fixed particle IDs. We used the minimum-image
displacement and multiplied the mean of the endpoint velocities by the
code time interval. The median norm of the difference was 0.94 base
cells for matched IDs and 248.70 for shuffled IDs. The matched 99th
percentile reached 31.19 cells. The velocity estimate ignores changes
within the interval, including orbital motion. This diagnostic tests
identity consistency. It cannot measure force accuracy or certify the
redistributed restart. The two early snapshots do not select z=0 haloes.
