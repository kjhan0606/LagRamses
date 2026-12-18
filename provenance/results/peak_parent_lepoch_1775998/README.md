# Smaller expansion step for the LCDM parent

Grammar 1775998 reduced aexp_step_limit to 0.025. The other settings,
executable, sources and ICs match 1774585. The calculation reached
a = 0.02000715729523425 in 28 steps instead of seven. The final gas
contrast RMS was 0.08258977 versus 0.08259296 at the original step.
Full checksums passed on Grammar. The single snapshot and rank logs
stay at /gpfs/kjhan/RAR_QUMOND/runs/peak_parent_lepoch_1775998.

The original script wrote LCDM100_EPOCH_VERIFIED for minmod_quarter.
This marker is preserved. Commit 69efd58d corrects future runs and
checks this historical job by revision, namelist and step count.
