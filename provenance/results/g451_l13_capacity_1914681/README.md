# G451 L13 fixed-capacity recovery

The original ΛCDM reader job 1914117 ended during fine-level AMR creation.
Its rank logs recorded a maximum request of 2,384,791 octs against an
allocation of 1,535,296 octs per rank. The run stopped before the first
hydrodynamic step and produced zero checkpoints. Slurm recorded the
failure during the MPI step.

Grammar job 1914681 validated a new staged input that points to the same
GRAFIC files and uses the same scientific namelists except for the
allocated grid and particle counts. It completed in 76 seconds using
revision 10db9257811e80690d763166ff0f0839c6acce02. The earlier staging
attempts exposed missing test-helper imports, which the final isolated
batch verified. The fixed grid budget allows 25 percent above the
largest observed ΛCDM rank request and rounds up to a 64-oct block.
The same aggregate grid budget is used in the two branches. The ΛCDM
particle allocation allows eight particles per allocated oct. The
baryon-only QUMOND allocation for stars and sinks uses the original
particle limit. The [memory calculation](memory.json) includes the
larger fixed arrays and 25 percent aggregate RSS headroom.

The first-step jobs use 32 ranks for ΛCDM and 64 for QUMOND, with 16 ranks
per shared node. They request 400 and 384 GiB per node respectively.
Each stops after the first checked integration step and is configured
to produce zero snapshots and zero backups.

The [queue receipt](jobs.psv) connects the two retries (1914693 and
1914694) to controller 1914695. After the initial checks, the controller
uses the measured MPI times and memory to size both first common
snapshots. The registered follow-ups cover the paired kinematics
report, the L12/L13 comparison, and the continuation to the common
redshift-49 reference through redshift 71.

QUMOND began at 04:45:31 KST and ΛCDM at 04:46:02 KST on 2027-01-01.
The formerly held QUMOND job 1914118 was cancelled after both validated
replacements entered the queue. The recovery receipt is at
/gpfs/kjhan/RAR_QUMOND/analysis/g451_l13_capacity_submission_10db9257811e/graph.

## QUMOND decomposition

Job 1914694 stopped during L13 grid creation. The largest request was
7,996,595 octs on one rank against an allocation of 1,490,496. The rank
zero log showed no remapping through the finer GRAFIC levels. The
QUMOND deck set nremap = 0, while the ΛCDM deck used nremap = 10.
A positive value triggers load balancing after every initial
refinement level in the GRAFIC reader.

The next QUMOND job, 1914742, uses the same L13 fields and allocation
from stage 1914681 and selects the ΛCDM remap period of 10. The
gravity, cooling and feedback configuration comes from the same
pinned namelist. Revision 661d92d6f593786c911771c05fcb4652e753ee2f
verifies from the rank-zero log that the first four refinements
rebalance before the creation of level 13. ΛCDM 1914693 continued on
its existing MPI allocation.

The [new queue receipt](balanced-jobs.psv) connects these two writers
to controller 1914743. The recovery receipt is at
/gpfs/kjhan/RAR_QUMOND/analysis/g451_l13_balanced_q_submission_661d92d6f593.

## Initialization-only QUMOND retry

Job 1914742 passed GRAFIC hierarchy creation. Its log recorded 332.67
seconds of initialization. The synchronized QUMOND stage-history guard
stopped the job before the first integration step because the namelist
permitted runtime remapping. This identified a separate constraint
after the grid-capacity check.

Revision 29163ddb689eac8d0aff5ca2e79d234a1c07696e separates the two
operations. The opt-in remap runs during fresh GRAFIC initialization
and leaves nremap = 0 for time integration. The isolated build job
1914780 uses the verified QUMOND donor build and recompiles only the
initial refinement object. QUMOND first-step job 1914822 waits for
that build. Controller 1914823 waits for the first steps of 1914822
and the running ΛCDM job 1914693. The downstream z71, resolution and
kinematics registration jobs are 1914824, 1914825 and 1914826.

The live queue at 04:59 KST on 2027-01-01 confirmed this dependency
chain. The QUMOND build was pending and ΛCDM was reading its initial
particle fields. The G451 L13 galaxy comparison awaits the paired
checkpoints.
