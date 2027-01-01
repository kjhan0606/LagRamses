# Particle workspace for G451 QUMOND restarts

The original L13 QUMOND namelist allocates 65,536 particle slots on
each of 64 MPI ranks. The fixed-size particle array holds local
stars and black-hole cloud particles. The stellar birth routine
stops when it runs out of slots. A concentrated stellar population
can reach the local limit while much of the allocation remains
unused elsewhere.

The L13 QUMOND continuation starts with at least 1,048,576 slots per
rank. It uses the maximum particle count in the verified HDF5 writer
inventory to provide more headroom if a later checkpoint needs it.
The first increase reserves 240 MiB per rank in the planner using the
existing 256-byte allowance for an added particle slot. The launcher
checks the effective namelist. The halo selection, stellar and sink
physics, MPI layout and output clocks continue to use the parent run.

Grammar job 1916363 tested the array change with the verified
production cooling executable on four ranks. Both arms read the same
step-four checkpoint and used 2,000 sink slots. At step eight all 250
numerical HDF5 datasets agreed exactly. The endpoints contained 65
stars and two black holes. All ranks agreed on 152 AGN depositions and
16,872 accretion records. The most populated rank contained 1,532
particles in this fixture. Slurm recorded 425,360 KiB peak rank RSS
for the control and 451,848 KiB for the expanded arm. The job and all
three MPI steps completed. [Native results](result.json) and
[Slurm accounting](slurm.psv).

Seventeen regression tests passed. The archived inputs and diagnostic
records identify the runs. The three temporary snapshots were hashed
and removed after the comparison.
