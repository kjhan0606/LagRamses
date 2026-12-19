# Matched early zoom field comparison

**Recovery on December 19.** See the [updated job dependencies](peak_segment_recovery_2026-12-19.md). The original schedule below predates the node failure.

The calibrated QUMOND and ΛCDM zooms 1782728 and 1782492 are scheduled at
the same expansion factor, not necessarily at the same cosmic proper time.
The initial phases and primordial amplitude are paired; background expansion,
transfer functions and the presence of CDM differ. Their first matched
checkpoint is an early-universe state, not a formed galaxy.

Grammar job 1782544 tested the new comparison against two existing pilot
snapshots and the archived 1782171 measurement. It required identical
tagged cell counts, common cells and physical grid spacing, and agreement of
all acceleration and velocity increment statistics to relative tolerance
1e-11. A small analytic coordinate-alignment control ran first. This job
read existing snapshots and wrote only small diagnostic files. It completed
successfully in 2 minutes 41 seconds; see the [compact result](results/peak_calibrated_segment_compare_pilot_1782544/README.md).

Grammar job 1782551 waits for both 1782544 and the calibrated ΛCDM job
1782492, which itself waits for QUMOND segment 1782728. The QUMOND output
is published at the former 1782466 path only after its validation. It reads QUMOND
`output_00002` and ΛCDM `output_00001`; verifies the actual recorded expansion
factor, snapshot units and input hashes; and evaluates physical acceleration
and peculiar velocity increments across common L14 leaf-cell segments. It
records comparisons over one, four and sixteen cells with several distances
from missing or untagged cells. It requests one CPU, 32 GiB and 45 minutes,
and writes no new snapshots or backups.

The result will describe early gas fields only. It is neither a galaxy
rotation curve nor a baryonic radial-acceleration relation, and it does not
separate gravity from initial-transfer and background differences. Report it
only after the inputs, pilot and result checks have actually passed.
