# Group 434 L8 thermal failure in the adaptive zoom

The [diagnostic evolution](../g434_trace12_1755500/launch.md) 1755500 was rejected as intended when negative internal energy recurred. No restart is approved. The trace, effective namelist, and rejection lines are in [trace](trace). No snapshots or backups were written.

The first replay audit 1755863 compared rank lists in different orders. Its negative match flag was spurious. Grammar 1759093 ran the [corrected parser](../../tools/g434_trace_audit.py) at cca4e956, exercised out-of-order reports, perturbed a minimum, and rejected a duplicated stage. The cell table agrees byte for byte across both audits. All four ranks, six counts in total, and rounded rank minima now agree across the original, replay and post-kick traces. The original log contains no cell coordinates. The comparison cannot establish identity of the original leaves.

[Six replay leaves](cells.csv) have mask zero and already show negative conserved and auxiliary internal energy at the first recorded stage, after the flux update. All six use the auxiliary branch. The commit agrees with the recorded auxiliary value within floating-point tolerance. The negative sign persists through the half kick. The last sample after restriction and cooling is positive. A positive final state cannot validate the preceding hydrodynamic update.

The trace places the earliest observed failure before the recorded gravity source, pressure work and energy choice. Separating an invalid input from the transport update requires the pre-flux state. Retain the physical rejection. Do not infer convergence, a star formation history, or a galaxy force curve from the rejected run.
