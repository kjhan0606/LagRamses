# Synthetic migration of live stellar particles

Grammar 1777161 used the three GRAFIC levels and the forced coarsening
procedure of 1777104. It used L5 as the maximum level so the half-cell
motion limit referred to L5. The Bondi sampling sphere is too large in
this geometry. Initialization rejected 1777140, so sinks and AGN were
switched off for these stellar transport tests. Cooling, enrichment and
stellar feedback were active.

The test harness gave the existing stars an impulse of (2,4,0) in code
velocity units at the start of index 5. This impulse is artificial and
changes energy and momentum by design. Gas-driven refinement requests
stopped at index 4. All changes were confined to isolated test builds.
The slower trial 1777153 with (0.2,0.4,0) stopped at index 16 with
nonpositive internal energy in an L4 cell. Faster motion shortens the
elapsed time. Its success does not resolve that thermal failure.

All 33 stars crossed a periodic seam and changed MPI owner at least once
in the 50 steps. The audit counted 34 owner changes and checked both
kicks, drift, individual stellar masses during transport, and the
post-birth count and stellar mass against the global inventory. The
largest displacement along any coordinate was half an L5 cell. The
maximum elliptic residual was 9.89e-10 or less. The maximum normalized
inventory error during remapping was 4.29e-16 or less. Raw particle
tables are on Grammar in /gpfs/kjhan/RAR_QUMOND/runs/peak_cloud_move_v3.
