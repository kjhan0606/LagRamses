# Synchronized QUMOND restart with a higher level cap

Grammar job 1765577 ran revision `ec18d9d2` on four MPI ranks. The
unchanged executable wrote a cap-10 checkpoint at step 4 and a
continuous reference at step 8. The relinked executable restarted
from step 4 with cap 11 and wrote one comparison snapshot at step 8.
The first two snapshots belonged to the continuous comparison.
No backups were written. The test kept the stellar, cooling and
sink source switches on and used high birth thresholds to keep
particles and physical sinks absent through the comparison.

The three-component stored Hilbert keys scale by exactly eight.
The reader verifies the full periodic key extent and the original
owner of every received AMR grid, as Astra 6.3 advised in the
read-only design review. The final owned oct counts, coordinates
and child flags agree, as do the restart steps, expansion factors,
proper-time clocks and source generation numbers. The maximum
relative hydro field difference is 3.019e-9 and the maximum
relative gravity field difference is 4.558e-13. These are maximum
absolute differences divided by the maximum reference amplitude
of each field on the corresponding level.

The test exercised the empty added level and did not create new
leaves at that level. To measure real refinement, populate a newly
permitted level and follow it through the subsequent synchronized
step. Keep the old source constraints. In particular, a raised cap
changes the legacy Bondi sampling scale. The reader rejects
extension when a checkpoint already contains physical sinks.
The production Group 434 setup still needs an isolated checkpoint
and a measured refinement footprint before extending its cap.

The initial attempts found a stale Fortran module include path
(1765560), a cap too low for the test fixture's Bondi sampler
(1765565), and a key-range check that used grid-centre extrema
instead of the unit-box extent (1765573 and 1765574).
The passing test used the synchronized build modules, the
pre-birth cap-10 fixture, and the exact periodic key range.

[Summary](summary.json) · [Effective continuous namelist](continuous/effective.nml)
· [Effective resumed namelist](resume/effective.nml)
