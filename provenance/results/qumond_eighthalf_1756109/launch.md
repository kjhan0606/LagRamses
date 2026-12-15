# Fixed interval L8 time refinement

Grammar 1756109 uses 214334abfd47772280e3eb52aea6412cd4425531.
The [earlier L8 calculation](../qumond_liveeight_1756061/failure.md)
stopped in the eighth update. Here we keep the same physical and mesh
parameters, input generator, binary, particle capacity and duration.
Each of the 16 updates uses 0.025. One CPU, 48 GiB and two hours were
requested. The effective file is
/gpfs/kjhan/RAR_QUMOND/runs/qumond_l8_half_from_1756061/l8/seed/effective.nml
with digest 32b8188f595cd1e3d03031440d78c33edf0aa4441491e79b3ab4031205e1ec1d.
Only diagnostic output is scheduled. The future aout 1.1 and tout 1e100
and the periodic intervals of one billion steps leave no scheduled
snapshots or backups.

Grammar 1756121 depends on success of 1756109. Revision 90fe853
checks the time and scale factor at matched epochs. The analysis
uses L7 step labels 0, 3, 8 for L8 half steps 0, 6, 16. Each force
reference uses its own frozen L8 density. The reported source change
relative to L7 includes differences from both spatial and temporal
refinement. Grammar 1756127 separately compares the original step size
through step 3 only. No trajectory is assumed to have passed here.
