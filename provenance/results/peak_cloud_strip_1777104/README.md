# Four-rank coarsening test with live stars and a physical sink

Grammar 1777104 ran two variants of a7548a3a at identical initial
conditions, with the same namelist and the same cloud side (two L5 cells).
The job rebuilt two files in isolation. From coarse index 4 it skipped
userflag_fine in both variants. This removes the physical refinement
requests while preserving the mandatory tree rules and smoothing.
The control also bypassed parent protection from index 4. The script
contains both test modifications. Production sources were unchanged.
Job 1777101 stopped before evolution because the link parser did not
expect trailing library flags. Revision a5fcf9be corrected that parser.

The job compared ten pre-intervention publication records. Direct comparison
of all 14 printed gravity summaries available in the control also shows
identical values through the first publication at index 5. These summaries
do not establish cellwise equality. At index 4 both meshes shrank from
1037 to 960 leaves. At index 5 each rank flagged two additional L3
parents in the protected run. This kept their L4 children and triggered
the normal buffer pass. The count was eight per epoch through index 8.
No claim about the number of distinct parents across time follows.

The unprotected control stopped at index 5 with the fixed-width overlap
error on all four ranks. Its nonzero exit was expected. The protected
run completed with 33 stars and one physical sink. The largest normalized
gas inventory change across remaps was 4.09e-16. The maximum reported
relative elliptic residual was 9.71e-10. Neither branch wrote snapshots
or backups. The imposed loss of refinement suppresses new stellar births.
This fixture tests coverage during coarsening, not the galaxy stellar mass
or an observed acceleration relation. Migration across the protected
region still requires a moving-source test.
