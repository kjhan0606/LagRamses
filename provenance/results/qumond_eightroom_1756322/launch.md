# End-of-step particle capacity replay

Grammar 1756109 reached all 16 gas updates before star formation
reported no free particle slots. Its downstream 1756121 was cancelled.
The final ledger before new stars shows 115713 stars and 2109 sink
cloud particles. This did not complete the final stellar source update.

Grammar 1756322 (21b4986) repeats the full run with only nparttot
increased from 120000 to 130000. It uses 48 GiB and one CPU, and
retains the original 16 steps of 0.025 without scheduled outputs.
The file is /gpfs/kjhan/RAR_QUMOND/runs/qumond_l8_room_from_1756109/l8/seed/effective.nml.
Grammar 1756328 (f6cdbd9) checks the time alignment, force and mass
ledger only if the repeat completes. Neither submission establishes
the success of the replay.
