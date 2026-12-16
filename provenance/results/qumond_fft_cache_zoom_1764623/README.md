# First full-size test of cached QUMOND prolongation

The isolated Grammar replay 1764623 used the Group 434 checkpoint
and 16 CPU ranks. The archived 1764366 timing used the same
checkpoint, input parameters, and rank count. All solver iteration
counts agree. Both jobs wrote no new snapshots or backups.

The application took 1230.284 s with cached interpolation geometry
and 1469.160 s in the earlier profile. These runs used grammar089
and grammar014, respectively. A matched-node control without the
cache is 1764672 on grammar089. The current pair mixes possible
effects of code, hardware and concurrent node load.
