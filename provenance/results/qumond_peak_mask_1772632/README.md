# Coordinate and epoch checks for the first QUMOND zoom checkpoint

Grammar 1772632 passed in 10 seconds. The registered L13 mask contains
3,764,250 complete octs, or 30,114,000 cells. Substituting a different
oct at the same total count produced eight missing and eight extra cells.

The independent Group 434 checkpoint test used run 1765622. My first
attempt (1772629) selected the linked input 00003 by mistake. The epoch
comparison rejected it. The corrected test explicitly checks rejection,
then selects 00004 from checkpoint.sha256. The saved expansion factor,
step 72, child coordinates and 72,006,460 leaf count agree with the log
and parent flags through L12. The stored mesh has 6,773,303 L12 octs.

These tests exercise the L13 input reader and the L12 snapshot reader
separately. The first L13 checkpoint must still pass the combined check.
The initial mask comparison applies to the four-step pilot only. Gas
advection can move the high-resolution region during longer runs.
