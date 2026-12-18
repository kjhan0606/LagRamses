# Group 434 full-physics epoch synchronization

Grammar 1778679 checked the QUMOND checkpoint at step 195 and the
verified LCDM preflight 1767663. The HDF5 scale factor agrees with
the RAMSES info file. The source generation matches the step number.
The regenerated candidate input matches the effective input from
[the fresh z = 99 evolution](../lcdm_g434_fullphysics_fresh_1767882/)
byte for byte. This test ran no simulation and wrote no checkpoint.

Grammar 1778681 depends on successful completion of 1765640. It checks
the new output 00006 and constructs the next LCDM candidate using
the measured epoch. Only the output scale factor may differ from
the earlier input. The pending job only prepares a candidate. Check
the installed input, physics and storage before releasing a simulation.
The fresh calculation avoids the [restart limitation](../g434_restart_claude_20261217/).
The existing job 1766150 uses the earlier comparison setup and remains
separate. No active trajectory or held restart was changed.
