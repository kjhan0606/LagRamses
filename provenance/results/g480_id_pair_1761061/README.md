# Matched identity test at the end of coarse interval two

Grammar 1761061 at a1703b96 used the [instrumented build](../../tools/g480_id_build.sbatch) 1761052 at 274ba462. Compare a continuous two-step integration without output to a one-interval restart from the [retained checkpoint](../g480_tight_1760953/README.md). The [analysis](../../tools/g480_id_pair.py) checks each of 30,465,513 integer identities exactly once per branch, verifies the mass label per ID, and matches every count in the original two censuses at step two. Trace records sample active lists at update_time. They are not synchronized circular velocities.

Distances use the shortest periodic displacement in box units. Velocity differences use code units and the ratio of Euclidean norms across particles in each group. The transition columns in [comparison.json](comparison.json) are mass level, continuous grid level, resumed grid level and count. The examples list up to the first 100 affected IDs, mass levels, original and resumed mesh levels, and norms of position and velocity changes. The full catalogues remain on Grammar. Decompress the logs to check the archived subset with sha256sum -c --ignore-missing artifacts.sha256.

## Results

17 particles changed mesh level. One mass-10 particle went from 10 to 9 and three went from 10 to 11. Five mass-11 particles went from 10 to 11 and eight in the reverse direction. The earlier lower bound of seven missed compensating changes. All IDs and masses match. Positions differ for 13,526,315 particles. The maximum separation is 8.213e-8 box lengths. Every particle has a nonzero velocity difference, with a relative RMS of 0.04395% over the entire box. Even for the unchanged-level subset the ratio is 0.04395%. The 17 reassignments do not capture the extent of the velocity discrepancy. These counts include differences at floating-point precision.

## Energy history

Grammar 1761101 at 88c33e83 checked the [HDF5 header and common reference](energy/energy.json). At revision 9caad937 patch/lagRamses/amr_step.jaehyun.f90 calls dump_all before update_time. The first dump already contains zeros for const, mass_tot_0, epot_tot_int and epot_tot_old. Both HDF5 routines explicitly transfer those fields. restore_hdf5.f90 sets nstep_coarse_old to the current step. Consequently the resumed branch passes the step-one reporting point without initializing its reference. This is a timing issue in the first checkpoint. No evidence here indicates that the reader discarded a nonzero reference.

Use the first continuous potential P1 and kinetic energy K1 as a shared reference C = P1 + K1. Recompute I = (P1 + P2) ln(a2/a1)/2 separately for each branch. The [analysis](../../tools/g480_econs.py) verifies the continuous integral and printed result. The common diagnostic (K2 + P2 − I − C)/(K2 − P2 + I + C) equals 1.46096e-6 continuously and 3.64137e-7 on restart, a difference of −1.09682e-6. The smaller magnitude cannot establish a more accurate trajectory. The diagnostic remains a post-processing comparison. No evolution code or checkpoint was corrected.

For the energy manifest use the same two uncompressed logs as continuous.log and resumed.log respectively.
