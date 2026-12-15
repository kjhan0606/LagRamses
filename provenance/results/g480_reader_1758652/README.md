# First adaptive DMO step for Group 480

Grammar 1758652 ran a1c18465 with the original [instrumented binary](../g480_build_1758572/README.md). This uses the [same L11 inputs](../g480_ic_1758457/README.md), eight MPI ranks and a 96 GiB Slurm request. The largest task used 1,671,100 KiB. The run took 169 s and wrote no snapshots or backups.

The [effective namelist](effective.nml) initializes from the GRAFIC map with ivar_refine = 0. During evolution m_refine = 8 and mass_cut_refine = 2 × 8⁻¹¹ in code units. Only the L11 particles contribute to the particle count criterion. Coarser particles still contribute to gravity. The two signatures, all initial mass bins and the five logged expansion factors match the [reference](../g480_reader_1758575/README.md). All 1,500,160 tracked sites started with unit occupancy. Fine multigrid took up to 11 iterations out of 100. The maximum reported residual was 9.123 × 10⁻⁵.

| Level | Initial grids | After the first step | Change |
|---|---:|---:|---:|
| 8 | 2,097,152 | 2,097,152 | 0.00% |
| 9 | 59,354 | 62,465 | +5.24% |
| 10 | 280,721 | 289,021 | +2.96% |
| 11 | 1,615,396 | 1,449,305 | −10.28% |

The [fixed buffer control](../g480_reader_1758643/README.md) retains all four counts. Adaptive derefinement changes the mesh supporting the same initial particles. The count change alone does not establish loss of particles, convergence or force bias. Track the fine particles and their force resolution during evolution. The density flags in [mesh.json](mesh.json) sample rank one only. Grid counts are global.

[Reader summary](reader.json) · [Log](run.log.gz) · [Target list](../g480_reader_1758575/target.xyz). The manifest refers to the uncompressed log.
