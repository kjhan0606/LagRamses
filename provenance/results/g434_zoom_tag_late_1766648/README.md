# Group 434 gas level-tag diagnostic at later checkpoints

Grammar job 1766648 validates the late-checkpoint runner against the
same two verified snapshots used by job 1766167 at z = 97.50 and 94.52.
The JSON output is byte identical to the earlier result. The job
verified the checkpoint and five level-tag input hashes for both runs.
It used two CPU cores, 8 GiB and a 20-minute limit. It read existing
snapshots and wrote no snapshots or backups.

The identical diagnostic is scheduled on the existing QUMOND outputs.

| Target | Earlier checkpoint | Later checkpoint | Grammar job |
| --- | ---: | ---: | ---: |
| z ≈ 65.7 | 1765622 | 1765639 | 1766654 |
| z ≈ 49 | 1765639 | 1765640 | 1766655 |

The passively advected scalar records the mass-weighted mean initial
refinement level. The bounds describe the tags in gas occupying each
current region. A mean tag does not identify an individual parcel or
identify the first collapsing object. The interpretation also requires
checking tracer validity and gas mass and tag-moment changes when
stellar formation or feedback converts and returns gas. The earlier
global-mass tightening must not be applied blindly after those events.

Combine each result with the scheduled dense-gas and convergence
diagnostics before choosing material for a higher-resolution branch.
