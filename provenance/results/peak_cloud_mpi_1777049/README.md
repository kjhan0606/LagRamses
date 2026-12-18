# Protecting parents of occupied cloud cells

Build 1777028 compiled a7548a3a from scratch and passed the frozen
tests with both preconditioner settings. In a separate build, 1777043
passed the two-rank exchange but the bounds checker then caught missing
numbtot allocation in the synthetic serial mesh. The regular AMR startup
already allocates this array. Revision e1a31a4b supplies the actual grid
counts in the test as well.

Job 1777049 rebuilt all six changed units against the pinned 1776581
objects with Intel bounds checking. The two ranks alternated synthetic
child hits before both emptied their lists. The test used the native
integer ghost exchange in both directions. It verified the remote parent
and its ghost, including disappearance of stale flags. Serial checks
verified two levels, duplicate inputs, union, stale flag removal and
the broad-cloud bypass. The MPI test supplies local recipient indices.
It does not exercise the Hilbert routing of particle positions.

For a cloud side between one and two child widths, protect its parent
before the usual buffer pass. Finer descendants already trigger the
normal parent rule. Each source uses the map from the last gravity
publication. This covers coarsening of existing supports. It cannot
repair an unresolved source at first deposition or after an excessive
drift. The original fail-closed overlap check still applies.
