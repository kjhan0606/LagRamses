Grammar 1778771 read the step-eight QUMOND header and checked the
epoch against the L14 target from 1778566. The two generated inputs
match the archived L13 and L14 LCDM runs 1778200 and 1776871 byte for
byte. The cross-check allows differences in the IC levels, maximum
AMR level, birth level and mass threshold. The stage writes no RAMSES
snapshots and launches no simulation.

For step 160 use peak_cut13_sync.sbatch in segment mode after 1778577.
Audit both proposed decks at their final run paths before release.
The new epoch will change the conversion between cells and physical
radii. Recompute the weights at fixed physical radii.
