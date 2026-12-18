# Synchronizing the LCDM zoom with a QUMOND checkpoint

Grammar 1778566 read the step-eight QUMOND snapshot and verified
the source generation, time and file size against the earlier audit.
The expansion factor in HDF5 was 0.010075961922927113. We used
16 significant digits to reproduce the historical target. Starting
from the single-step LCDM pilot, the resulting input is byte identical
to the [nine-step LCDM run](../peak_zoom_lepoch_1776871/effective.nml).

The next comparison uses the measured expansion factor at step 160,
written with round-trip precision. The QUMOND step cap alone cannot
specify this epoch. We require agreement with the penultimate entry
in the segment log because step 161 occurs after the dump. The proposed
LCDM fractional expansion limit is 0.0025 and its step ceiling is 160.
These are independent integration settings. Only the output epoch
must match. The staging job generates a candidate input only. Audit
the installed effective input and available storage before release.
