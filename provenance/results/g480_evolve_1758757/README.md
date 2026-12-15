# Group 480 L11 adaptive DMO evolution through load redistribution

Grammar 1758757 completed 12 coarse steps in 16 min 48 s using e4cf2a89, the [census build](../g480_build_1758718/README.md) and the [L11 one-fluid ICs](../g480_ic_1758457/README.md). Slurm reports 1,776,200 KiB for the largest task. The [namelist](effective.nml) uses eight MPI ranks, nremap = 10 and the [adaptive refinement criterion](../g480_reader_1758652/README.md). No snapshots or backups were written.

The initial position and velocity signatures match the archived reader, and all 1,500,160 undisplaced trace sites have unit occupancy. Every coarse census preserves the four mass-bin counts across the box, including the redistribution between steps 9 and 10. The total is 30,465,513 particles with unit code mass. The base FFT solve and refined multigrid checks passed. The largest logged residual was 9.112 × 10⁻⁵ with tolerance 10⁻⁴ and the maximum iteration count was 11 of 100. The final reported energy diagnostic was 2.65 × 10⁻⁵.

| Step | Expansion factor at census | Finest particles on L10 | Finest particles on L11 | Coarser particles on L11 |
|---|---:|---:|---:|---:|
| 1 | 0.020510 | 1,331,743 | 11,591,425 | 53,767 |
| 10 | 0.025721 | 1,345,190 | 11,577,978 | 55,995 |
| 12 | 0.027048 | 1,356,658 | 11,566,510 | 56,568 |

Of the 12,923,168 finest particles, the share on L11 fell from 89.695% to 89.502%. This is a net shift in mesh occupancy. The counts span the entire volume, including the buffer, and do not measure halo contamination. The next comparison requires matched expansion factors and spatially resolved force measurements. The [parent labels](../g480_members_1758840/README.md) refer to the initial trace and cannot determine final membership.

[Step records](evolution.json) · [Run log](run.log.gz) · [Target list](../g480_reader_1758575/target.xyz). The manifest uses the uncompressed log.
