# Replay of the L8 internal energy failure

Grammar 1755500 depends on successful build 1755487. Revision 3154a4f
patches an isolated checkout of 56bc54a, the source for build 1752438.
The runner 55630c2 requests eight single-thread ranks on one node, 256 GiB
and eight hours. The [rejected run](../g434_negative12_1755425/README.md)
supplies the effective namelist, read-only IC references and stellar tables.
Their checksums are checked before and after execution.

The effective file is
/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_trace12_1755487/zoom/effective.nml.
This is the same 12-step z=99 pre-collapse test. L8–L13, hydro, gravity,
cooling, metal tracking and stellar feedback are enabled. Sinks, AGN, dust,
radiation transport and the Jeans floor remain disabled. The single aout
1.1 and tout 1e100 lie beyond the test. Both periodic clocks are 1e9.
Expected output is zero snapshots and backups, zero dump bytes, with
176 TiB free when staged. The trace holds 36 doubles and one integer per
local L8 cell during the last coarse update.

The six records per selected cell span the incoming flux update, gravity
source, pressure work, energy selection in set_uold, gravity half-kick and
cooling. Selection requires nonpositive reconstructed internal energy in
one of the last three states. The mask is from the final state. The pressure
threshold and auxiliary energy should be interpreted at phase 3. No
physical update is overridden. A repeated negative state causes the batch
to fail even if the diagnostic tables are saved. Inspect the MPI step,
TRACE_SAVED, raw.sha256, rejections.txt and trace12_*.txt before deciding
whether this reproduces the original six cells.
