# L13 startup using the compact inputs

The QUMOND and Newtonian gas tests 1778111 and 1778112 used the same
executable as the L14 runs and the [common gas ICs](../peak_cut13_inputs_1778097/).
They integrated one step from z = 99 and wrote no snapshots or backups.
The original postprocessing failed in both jobs because subtracting
only the L14 octets from the earlier mesh overestimates the number
of L13 leaves. Truncation also changes how many buffer grids RAMSES
creates on each coarser level.

Grammar 1778146 verified the input checksums, absence of output, normal
completion and original logs without rerunning the simulations. Both
meshes had 20,822,628 leaves. Starting with 256³ cells, each additional
octet replaces one leaf with eight. The independent sum of per-level
leaf counts gives the same result and their volumes sum to one box.
The check also requires coverage of the registered mask, identical
level populations across models and agreement with both the force
and gas inventories. The two runs reached a = 0.01000947043329947.
Maximum solver residuals were 9.94523e−10. No stars or sinks formed.

The original successors 1778123 and 1778124 could never start because
of the failed postprocessing. Their replacements 1778153 and 1778154
use the same effective decks with the paired audit as prerequisite.
The effective decks archived here apply only to the one-step tests.
The source and full-log manifests refer to the original Grammar paths.
