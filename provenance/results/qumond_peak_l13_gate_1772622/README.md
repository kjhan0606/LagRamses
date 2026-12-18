# Repeating the original L13 mass-conservation test

Grammar 1772622 completed one interval in 1 h 02 min 29 s using the
byte-identical effective namelist of the [failed test](../qumond_peak_l13_gate_1768859/README.md).
The original one-mean-density criterion again changed the leaf count from
47,600,715 to 111,414,780. With block sums and extended accumulation the
reported scaled discrepancies were zero at output precision for all 18 gas
components. The limits stayed at 1e-12 for mass and 1e-11 for the rest.
This agrees with the [independent sum](../qumond_peak_l13_regrid_diag_1769117/README.md)
that diagnosed cancellation in the original inventory.

The largest logged relative field residual was 9.895e-10 or less. The
endpoint was a = 0.01000222816632185. No stars or sinks had formed and
no snapshots or backups were written. Both input and artifact checksums
passed on Grammar. This verifies the first remap. It does not measure
local force accuracy at refinement boundaries or long-term conservation.
The four-step checkpoint trial 1772707 uses a different refinement threshold.
