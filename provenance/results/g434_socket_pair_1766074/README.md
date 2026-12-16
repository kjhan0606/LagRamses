# Group 434 QUMOND restart CPU placement

Grammar job 1766074 replayed the same one-step QUMOND hydrodynamic
restart twice on grammar021, an AMD EPYC 7543 node with two sockets.
The two serial replays used the same binary, effective namelist and
read-only input checkpoint. Both used 16 MPI ranks. The first replay
placed all 16 ranks on one socket. The second placed eight on each
socket. The executable reported the same core bindings as the probes.
Slurm returned exit 0. The output and input manifests passed checksum
verification. Neither replay wrote a new snapshot or backup.

| Placement | Elapsed time (s) | Mean rank time in the Poisson timer (s) |
| --- | ---: | ---: |
| 16 ranks on one socket | 1644.790 | 853.667 |
| 8 ranks per socket | 1770.397 | 925.867 |

The split placement took 7.64% longer. The mean rank time attributed to
Poisson increased by 8.46%. The parsed simulation and thermal summaries
matched byte for byte, including the 72,006,460 leaves, the final gas
mass and energy, and the RMS force. Equality covers the archived
diagnostics. Full field data were not saved.

One same-node pair gives a reason to prefer the packed placement when
the verified node type and CPU allocation match. The fixed
packed-then-split order leaves the timing sensitive to cache and node
load. The result gives no performance estimate for larger placements or
other nodes. Current production submissions were left in place.
