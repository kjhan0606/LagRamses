# Uniform baryon controls at Group 434 zoom epochs

Grammar 1775842 (QUMOND) and 1775861 (Newtonian baryons) each
completed 72 steps on a fixed periodic grid of 256³ cells. The
effective namelists differ only in use_mond. Both used the same
base gas fields as the zoom. They omit its finer IC modes and
disable sink creation and AGN on the coarse grid. No stars or
sinks formed during the interval in any of the four runs.

The evolution scripts returned nonzero after the executable
finished. The shell pattern for output folders included
output_policy.txt. The audit also expected 74 steps, the safety
cap, although the last scheduled output ends the run at step 72.
Jobs 1775968 and 1775969 checked the original inputs, logs and
outputs without rerunning either integration. They used new
directories with links to the original data. The archived manifests
include paths to files on Grammar. The HDF5 data remain on GPFS.

Both runs used a step of 0.085. The two snapshots per run have
a = 0.01046884562391525 and 0.01151114804179476. Each occupies
3,629,317,040 bytes. Each run has 16,777,216 leaves and a maximum
relative gravity residual of 1.16e-12. The logs show positive
second-solve iteration counts in 73 QUMOND publication records
and none in the Newtonian control. The final RMS accelerations
in code units are 1.10949e-6 and 2.50331e-8. Each acceleration
uses the gas distribution evolved in that model.
